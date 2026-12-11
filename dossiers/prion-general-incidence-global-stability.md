# Global stability of the endemic state in the reduced prion model with general (saturating) incidence

- **id**: `prion-general-incidence-global-stability` · **challenge**: protein-rna-folding · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. Attempts: 2 open Lean *statement* PRs (#32, #78), 1 open note with partial results on paper (#221), and 1 withdrawn placeholder (#177). Nothing merged; `Statements/` is empty on main.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The system, with k = 1/γ, p ≥ 0, f(I) = τ/(1 + ωM_p I) and all parameters positive (ω, M_p ≥ 0):

  V' = λ − V(δ + f(W^{kp}Q) W^k Q),  W' = γW(f(W^{kp}Q)V − μW),  Q' = μQ(W − 1),  on V, W, Q > 0.

This is the ε_p = 0 limit of the exact moment reduction of the prion growth–fragmentation PDE. The PDE has
polymerisation τx, fragmentation βx^γ with a self-similar kernel, and general incidence 1/(1 + ω∫x^p u)
(Gabriel 2015, system (13)) [R1].

Facts about the equilibria:
- R₀ = λτ/(δμ). For R₀ > 1 the endemic equilibrium (EE) is (V∞, 1, Q∞) with V∞ = (μ + λωM_p)/(τ + δωM_p) and
  Q∞ = (R₀ − 1)/(τ/δ + ωM_p).
- I re-derived these from W = 1, fV = μ and λ = δV + μQ, and they are correct. PR #221 also reports a Lean check
  that this is the unique positive equilibrium.

**Question.** Prove that the EE is globally asymptotically stable (GAS) on the open orthant whenever R₀ > 1, including
the cases p < 1 or δ < μ. Alternatively, find parameters with a periodic orbit.

Notes on the statement:
- "Greer–Pujo-Menjouet–Webb-type model" is loose. The *general-incidence* model is due to Greer, van den Driessche,
  Wang & Webb (SIAM J. Appl. Math. 68 (2007) 154–170; cited as [14] in [R1]). The mass-action prion PDE is Greer,
  Pujo-Menjouet & Webb (J. Theor. Biol. 242 (2006) 598–606, doi:10.1016/j.jtbi.2006.04.010; metadata confirmed via Crossref by the second agent, body not read).
- In [R1] the saturation uses the p-th moment ∫x^p u; M_p is a moment of the self-similar profile.
- [R1] proves GAS **of the PDE** for p ≥ 1, δ ≥ μ by passing through the non-autonomous ODE and an
  asymptotically-autonomous lemma.
  - The problem asks only about the limiting autonomous ODE. Lifting a result back to the PDE would additionally
    need Lemma 4.2 of Gabriel 2012 [R2] (asymptotically autonomous systems) and the spectral-gap results used in [R1].
  - A Lean proof of the ODE statement alone is what the contract asks for.
- "Otherwise, exhibit parameters with a periodic orbit": for a negative answer the verify_note asks for an
  interval-arithmetic proof of an isolated periodic orbit. The `lean` contract does not cover such a certificate;
  it would need a maintainer.

## 2. State of the art (verified)

- ✅ Gabriel 2015, Theorem 2 [R1]:
  - If R₀ ≤ 1, the disease-free equilibrium is GAS (for the norm |V| + ‖u‖₁).
  - If R₀ > 1, there is a unique EE. It is locally stable, and nontrivial trajectories cannot approach the DFE.
  - If p ≥ 1 and δ ≥ μ, the EE is GAS.
- ✅ Mechanism of the known case (Prop. 12 of [R1]). In variables (Y = V + P, Q, P), with P = W^kQ, the limiting system
  (15) reads
  Y' = λ − δY + (δ − μ)P,  Q' = μQ(P^γQ^{−γ} − 1),  P' = P(f(P^pQ^{1−p})(Y − P) − μ).
  - Its Jacobian sign pattern makes it an irreducible **cooperative** system exactly when p ≥ 1 and δ ≥ μ. Monotone
    dynamical systems theory (Smith's book, Thms 2.3.2, 4.1.1, 4.1.2) then gives convergence.
  - Outside that region the system is not cooperative and no Lyapunov function is known.
- ✅ [R1] Conclusion: the results extend to any *decreasing* incidence f. For *increasing* f, Gabriel 2012 [R2] proved
  periodic solutions exist. "Their classification in the general case is still an open question."
- ✅ Gabriel 2012 [R2]: for growth–fragmentation equations with nonlinear growth, either convergence (via a
  Lyapunov functional) or periodic solutions (via Poincaré–Bendixson or Hopf bifurcation), depending on the
  nonlinearity. The precise nonlinearities giving cycles were not checked in detail.
- ✅ Original mass-action prion model: Engler, Prüss & Webb (arXiv math/0507575) prove the threshold result. The DFE
  is GAS below threshold, and a unique disease equilibrium exists above it [R3]. Prüss, Pujo-Menjouet, Webb &
  Zacher (DCDS-B 6 (2006) 225–235, doi:10.3934/dcdsb.2006.6.225) is part I (bibliographic data confirmed via Crossref; body not read).
- ⚠️ The problem file says Gabriel's 2021 habilitation restates the question. Not opened.
- ⚠️ No later resolution was found: an extended web search in Dec 2026 returned only [R1] and its arXiv/HAL copies.
- **Numerics**:
  - The curators scanned 72,237 parameter sets (all EE locally stable; per the problem file).
  - PR #221 reports 300,000 local-stability tests plus 750 long simulations with no cycle (claimed in PR #221, not
    independently verified).

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Gabriel | Global stability for the prion equation with general incidence | 2015 | Math. Biosci. Eng. 12(4):789–801, doi:10.3934/mbe.2015.12.789 | https://arxiv.org/abs/1406.1807 | Thm 2, system (13)–(15), Prop. 12 (cooperative case), conclusion "open question"; journal data on aimspress page |
| R2 | P. Gabriel | Long-time asymptotics for nonlinear growth-fragmentation equations | 2012 | Commun. Math. Sci. 10(3):787–820, doi:10.4310/CMS.2012.v10.n3.a4 | https://arxiv.org/abs/1102.2871 | abstract: ODE reduction, Lyapunov functional, periodic solutions via Poincaré–Bendixson/Hopf |
| R3 | H. Engler, J. Prüss, G. F. Webb | Analysis of a model for the dynamics of prions II | 2006 (arXiv 2005) | J. Math. Anal. Appl. 324(1):98–117, doi:10.1016/j.jmaa.2005.11.021 (Crossref, second agent) | https://arxiv.org/abs/math/0507575 | abstract: threshold, DFE GAS below, unique disease equilibrium above |

## 4. Methods tried in the literature, and why they stall

- **Monotone systems (Hirsch / Smith)**: works only in the cooperative region p ≥ 1, δ ≥ μ [R1].
  - For δ < μ the Y-equation has a negative feedback from P.
  - For p < 1 the incidence argument P^pQ^{1−p} increases with Q, which makes ∂P'/∂Q < 0.
- **Lyapunov / Volterra functions** (as in the mass-action prion literature and [R2]): no function is known that
  handles the saturating incidence in general.
- **Geometric approach (Li–Muldowney second additive compound)**: standard for 3D epidemic models. PR #221 claims
  it works for p ≥ 1 with δ > μ/2, and for part of 1/2 ≤ p < 1. It needs uniform persistence plus a bound on a
  Lozinskii measure, which breaks down for small δ/μ.
- **Planar reduction**: when δ = μ, Y = V + P converges to λ/δ. The system becomes asymptotically planar, and
  Bendixson–Dulac plus Poincaré–Bendixson apply (claimed in PR #221).
- **Why it is hard**: with the non-cooperative structure, oscillations could in principle arise through a global
  (non-Hopf) bifurcation that local-stability scans cannot detect. [R2] shows cycles occur for related
  nonlinearities.

## 5. Computations, software, code, OEIS

- A useful identity, which I verified: with P = W^kQ,
  P'/P = kW'/W + Q'/Q = (fV − μW) + μ(W − 1) = fV − μ,
  so (V, P) satisfy V' = λ − δV − fVP, P' = P(fV − μ), and W enters only through f's argument W^{(p−1)/γ}P.
  - For p = 1 (or ωM_p = 0), (V, P) is an autonomous planar SIR-like subsystem driving W and Q. This is why p = 1
    is easy (PR #221 region R4).
- Numerical exploration: integrate in log variables (stiff for small γ). A periodic-orbit hunt should use
  continuation (e.g. AUTO / MatCont style) from Hopf points of nearby non-decreasing incidences, not random
  sampling.
- Lean/Mathlib: there are ODE existence and uniqueness results (`IsIntegralCurve`, Picard–Lindelöf), but no
  Poincaré–Bendixson, no LaSalle invariance principle and no monotone systems theory.
  - Any proof must either build these or use a strict Lyapunov function with explicit estimates.
  - The PR #32 statement uses `IsIntegralCurveOn … (Set.Ici 0)` with positive-orthant invariance assumed for the
    solution.
- OEIS: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open statement PRs (Lean, for maintainer review)**: both have CI route + check success. They are **duplicates**;
  a maintainer must pick one.
  - **#32** (theopavlove): defines `Params`, `Params.Legal` (γ, λ, δ, τ, μ > 0; ω, M_p, p ≥ 0), the field with
    `Real.rpow`, `ForwardSolution` as an integral curve on [0, ∞) staying in the orthant, and GAS as Lyapunov
    stability plus attractivity.
  - **#78** (gabriellignelli): asserts convergence for all positive parameters with R₀ > 1, again with real powers.
- **Open note #221** (Sy-Zhang, builds on #32). All claims below are from PR #221 and not independently verified.
  - Lean-checked lemmas (in the note, not merged): the EE is an equilibrium; it is the unique positive one; and a
    positive equilibrium exists only if R₀ > 1.
  - Paper proofs of GAS in four regions:
    - R1: δ = μ, all p (planar reduction plus Bendixson).
    - R2: p ≥ 1, δ > μ/2 (Li–Muldowney).
    - R3: 1/2 ≤ p < 1, δ > μ/2 and R₀((1 − p) − γ(2p − 1)/p) < 1.
    - R4: p = 1, all δ (Volterra-type).
  - It leaves open δ ≤ μ/2 with p ≠ 1; p < 1/2 with δ ≠ μ; and the remainder of R3.
  - These proofs rely on Poincaré–Bendixson, LaSalle and Li–Muldowney, none of which is in Mathlib.
- **Closed**: #177 (ewre324), a withdrawn placeholder. Other ewre324 cumulative PRs touching this folder do not count.
- **Conflicts**: none. Nothing contradicts [R1].

## 7. Suggested first steps for an agent

1. Read [R1] §3 (Props 10–12) and the note in PR #221. The note's regions R1–R4 should be checked by a Verifier
   before anyone builds on them.
2. Work in the (V, P, W) or (m = V + P, ln P, ln W − γ ln P) coordinates. The first coordinate system makes the
   planar sub-structure visible.
3. Attack the hardest corner, δ ≪ μ with p < 1/2, numerically first.
   - Continue Hopf curves in (p, δ/μ, γ, R₀, ωM_p): check the first Lyapunov coefficient's sign and whether the Hopf
     locus is ever reached. The curators found none.
   - Look for saddle-node-of-cycles via long integrations from far-from-equilibrium initial data with large
     ωM_p (strong saturation).
4. For a positive answer, try a Lyapunov function of the form
   a(V − V∞ ln V) + b(P − P∞ ln P) + c·g(W) + d(Q − Q∞ ln Q), with g chosen to absorb W^{(p−1)/γ}.
   Use a computer-algebra sign check (SymPy) to search the coefficient space before attempting Lean.
5. For Lean: first get a reviewed statement merged (#32 or #78), then formalise an easy region (p = 1) as a stepping
   stone. That needs a LaSalle-type lemma, which is itself a sizeable Mathlib contribution.

## 8. Pitfalls

- The contract is **lean only**, and no statement is merged yet. Proofs cannot be accepted until a maintainer
  reviews `Statements/prion-general-incidence-global-stability.lean`.
- `Real.rpow` with real exponents p/γ and 1/γ is fine on the open orthant, but statements must keep trajectories in
  the open orthant (both PRs assume this for the solution).
- GAS means local (Lyapunov) stability **and** global attractivity. Attractivity from a numerical scan is not
  evidence of global stability; cycles born in global bifurcations are invisible to local scans.
- Do not confuse the PDE result with the ODE question (see §1). Also, the moment reduction holds only for
  τ(x) = τx and the self-similar fragmentation kernel.
- Gabriel's GAS for decreasing f covers *decreasing incidence functions in the cooperative region*. It does not imply
  GAS for p < 1 or δ < μ.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed.
  - R1 via the arXiv API and Crossref (MBE 12(4):789–801). Its PDF confirms Thm 2, Prop. 12 (cooperative when p ≥ 1, δ ≥ μ) and "still an open question".
  - R2 via Crossref (CMS 10(3):787–820).
  - R3 via Crossref: J. Math. Anal. Appl. 324(1):98–117 (2006), doi:10.1016/j.jmaa.2005.11.021. This was previously unchecked.
  - Also confirmed via Crossref: Greer–Pujo-Menjouet–Webb, JTB 242:598–606; Greer–van den Driessche–Wang–Webb, SIAM J. Appl. Math. 68:154–170; Prüss et al., DCDS-B 6:225–235.
- Corrections: metadata only (the R3 venue, the GPW DOI); the ⚠️ marks are lifted where metadata is now confirmed.
- Numeric claims spot-checked: I re-derived V∞ = (μ + λωM_p)/(τ + δωM_p), Q∞ = (R₀ − 1)/(τ/δ + ωM_p), and the identity P′/P = fV − μ with f's argument W^{k(p−1)}P. All are correct. PRs #32, #78, #221 and #177 match the digest; #221's regions match its PR text.
- Remaining unverified: PR #221's paper proofs; the habilitation (2021).
