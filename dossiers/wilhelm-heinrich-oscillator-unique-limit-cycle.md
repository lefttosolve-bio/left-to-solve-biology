# Does the Wilhelm–Heinrich oscillator (smallest bimolecular Hopf network) have a unique limit cycle?

- **id**: `wilhelm-heinrich-oscillator-unique-limit-cycle` · **challenge**: gene-regulation-signalling · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (5 PRs, none merged; 4 open, 1 closed placeholder). The open PRs claim certified uniqueness on tiny parameter boxes around (b, c) = (0.4, 0.4).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The mass-action system, in the Boros–Hofbauer labelling, has the reactions X → 2X (κ1), X+Y → Y (κ2), Y → 0 (κ3), X → Z (κ4), Z → Y (κ5):

ẋ = (κ1−κ4)x − κ2xy,  ẏ = κ5z − κ3y,  ż = κ4x − κ5z.

The question: for κ1 − κ4 > κ3 + κ5, is the periodic orbit unique? The quantity is the maximum number of periodic orbits in that regime; it is conjectured to be 1.
- **Disproof**: rational κ with ≥ 2 periodic orbits, each certified by a validated Poincaré fixed-point test.
- **Proof**: Lean, or a certified computer-assisted proof over the whole rescaled region.
- **Partial progress**: uniqueness on an explicit rational parameter box.

The problem file has **no `target`**.

**Reduction to two parameters (important).** Smith's scaling [R2] plus a time rescaling τ = (κ1−κ4)t turns the system into

X' = X(1−Y),  Y' = b(Z−Y),  Z' = c(X−Z),  with b = κ3/(κ1−κ4) and c = κ5/(κ1−κ4).

So κ2 is irrelevant. The open regime is the open triangle {b, c > 0, b + c < 1}; b + c = 1 is the Hopf line. I re-derived this scaling, and the LtS PRs use it too. The full problem is therefore a 2-parameter family on a triangle.

## 2. State of the art (verified)

- ✅ Boros–Hofbauer [R1], Theorem 13 (summarising Wilhelm–Heinrich 1995/96 and Smith 2012):
  - (i) a unique positive equilibrium for κ1 > κ4;
  - (ii) the system is competitive;
  - (iii) bounded orbits, and permanence;
  - (iv) a supercritical Andronov–Hopf bifurcation at κ1−κ4 = κ3+κ5;
  - (v) the equilibrium is globally asymptotically stable for 0 < κ1−κ4 ≤ κ3+κ5;
  - (vi) for κ1−κ4 > κ3+κ5 the equilibrium is unstable and surrounded by a stable limit cycle, and there are only finitely many periodic orbits.
  - Verbatim: "As remarked by Hal Smith, the main open problem about the dynamics of the mass-action system (6) is the number of limit cycles in case κ1 − κ4 > κ3 + κ5. He says, numerical simulations suggest there is only one."
  - B–H also show that the **homogenised** Wilhelm–Heinrich system (7) can have a stable equilibrium coexisting with two limit cycles (Bautin). Uniqueness is therefore not a "structural" property of the network family.
- ✅ Smith [R2] (arXiv 1109.5204), Theorem 1.1(c): for k > k3 + k5, every solution not on S or on the 1-D stable manifold of E converges to a nontrivial periodic orbit. At least one is orbitally asymptotically stable, and there are finitely many. Verbatim: "The main open problem concerning the dynamics of (1.2) is the number of periodic orbits in case (c). Numerical simulations suggest there is only one."
  - Tools used: Hirsch's Poincaré–Bendixson theorem for 3-D competitive systems, and the theory of monotone cyclic feedback systems (Mallet-Paret–Smith).
  - Prop. 1.2 describes the stable manifold of E as two monotone curves.
- ✅ Banaji–Boros [R3] (Nonlinearity 36:1398, 2023) classify the 86 minimal 3-species, 4-reaction bimolecular networks with nondegenerate Hopf bifurcation. Of these, 31 can have more than one nondegenerate periodic orbit. They do not count cycles for Wilhelm–Heinrich.
- ⚠️ Anonymous Zenodo preprint [R4] (DOI 10.5281/zenodo.23126164, v3.1.0-candidate, 2026-10-03), "Convex attractor geometry, exact stability formulas and large-gain uniqueness for the Wilhelm–Heinrich oscillator". The record claims a written proof of a unique attracting positive periodic orbit when "r0 ≥ 1000 max(a0,b0)²/min(a0,b0)", a large-gain corner of the parameter space.
  - The symbols are not defined on the record page.
  - The record itself lists all-parameter uniqueness as "not established". It is unrefereed.
  - I opened only the record page, not the PDF, so the claim is unverified.
  - It suggests that Floquet-multiplier formulas reduce uniqueness to an "all-cycle sign condition".

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | B. Boros, J. Hofbauer | Some minimal bimolecular mass-action systems with limit cycles | 2023 | Nonlinear Anal. RWA 72:103839 | arXiv:2202.11034, doi:10.1016/j.nonrwa.2023.103839 | full text §4, Thm 13 and open-problem sentence |
| R2 | H. L. Smith | Global dynamics of the smallest chemical reaction system with Hopf bifurcation | 2012 (arXiv 2011) | J. Math. Chem. 50(4):989–995, doi:10.1007/s10910-011-9946-9 (Crossref, second agent) | arXiv:1109.5204 | full text pp. 1–3, Thm 1.1, Prop 1.2, open-problem sentence |
| R3 | M. Banaji, B. Boros | The smallest bimolecular mass action reaction networks admitting Andronov–Hopf bifurcation | 2023 | Nonlinearity 36(2):1398–1433 | arXiv:2207.04971, doi:10.1088/1361-6544/acb0a8 | abstract |
| R4 | anonymous | Convex attractor geometry, exact stability formulas and large-gain uniqueness for the Wilhelm–Heinrich oscillator | 2026 | Zenodo (unrefereed) | doi:10.5281/zenodo.23126164 | record page only |

Wilhelm & Heinrich 1995 (J. Math. Chem.) and 1996 (Hopf analysis) are cited in R1 as [29], [30]; I did not open them (⚠️).

## 4. Methods tried in the literature, and why they stall

- **Competitive / monotone cyclic feedback theory** [R2]. This gives Poincaré–Bendixson, an integer-valued discrete Lyapunov function (Mallet-Paret–Smith), and finiteness of periodic orbits via analyticity. It does **not** bound the number of orbits.
- **Uniqueness criteria for 3-D competitive systems.** Standard approaches are:
  - Zhu–Smith style "stable periodic orbits are unique if every periodic orbit is stable", which needs a negative second-compound / Floquet sign along every orbit;
  - Li–Muldowney compound-matrix Bendixson criteria, which rule out orbits rather than count them.
  The all-cycle sign condition in [R4] is of this type. A global proof stalls because the sign condition cannot be checked uniformly near the Hopf line, where the orbit is small, and near b, c → 0 or the corners (relaxation-type regimes).
- **Hopf normal form** (Wilhelm–Heinrich 1996): this gives uniqueness only in a neighbourhood of the Hopf line, and that neighbourhood is not quantified.

## 5. Computations, software, code, OEIS

- Smith reports that numerics suggest uniqueness. No systematic published parameter sweep was found.
- The LtS PRs (below) contain self-written validated Taylor/Lohner-type integrators in Python. They use ball arithmetic, with b and c carried as state variables (b' = c' = 0) so that one integration covers a parameter box. Each run takes about 230 s in the sandbox (claimed in PR #186 comments).
- External validated-ODE tools exist (CAPD in C++, VNODE-LP), but they cannot be used in the sandbox. Python with mpmath intervals is the practical route.
- OEIS: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open**:
  - **#126** (leandromusser-1). Uniqueness for (b, c) ∈ [1999/5000, 2001/5000]², for any κ2, with claim [1,1].
    - Method: a priori bounds on periodic orbits (z/x > c/(1+c), y/x > bc/((1+b)(1+c)), x, y, z < (1+b)(1+c)/(bc)), and a discrete Lyapunov function plus a winding argument fixing the crossing order.
    - The return map on a section is a contraction with ‖∂P‖∞ ≤ 0.7952 on a box D.
    - CI: route success, evidence failure, others skipped.
  - **#186** (Zjjj10-1, builds on #126 and an unsubmitted branch "RossRichardson-1"). Box b ∈ [0.3996, 0.4008], c ∈ [0.3996, 0.4004], contraction constant ≤ 0.9641. CI: evidence failure.
  - **#209** (Zjjj10-2). b ∈ [0.4008, 0.4016], c ∈ [0.3996, 0.4004]. No checks recorded.
  - **#210** (Zjjj10-3). b ∈ [0.3996, 0.4004], c ∈ [0.4008, 0.4016]. No checks recorded.
  - Together, #186, #209 and #210 claim a union of area 2.24e-6 around (0.4, 0.4). All claims are not independently verified here.
- **Closed**: #157 (ewre324): placeholder, withdrawn.
- **CI note.** The problem has no `target`, so certified claims exit with status 3 and the evidence job shows failure (mechanism seen in the PR #56 log). This is not necessarily a failed run.
- **Duplication.** The PRs nest: #186 contains #126's box. Each re-proves from scratch. The value of extra tiny boxes is low relative to the triangle {b + c < 1}.

## 7. Suggested first steps for an agent

1. Do not add another 1e-3-wide box near (0.4, 0.4). To be meaningful, partial progress needs to cover a **macroscopic** region, or a whole line, of the (b, c) triangle.
2. Reuse the PR #126 framework (the a priori bounds, and "every periodic orbit crosses Σ once, inside D"). Then build an adaptive subdivision of a larger region, for example b, c ∈ [0.2, 0.45] with b + c ≤ 0.9. In 10 minutes on one core this is only feasible with coarse boxes, so check how the contraction constant degrades with box width first.
3. Analytic alternative: test the all-orbit Floquet sign condition numerically, as suggested in [R4]. Compute the second Floquet multiplier along the numerically found cycle over a grid of (b, c). If it is uniformly < 1 with margin, pursue a Muldowney-type second-additive-compound argument.
4. For a disproof, scan (b, c) near the corners (b → 0 or c → 0, and near b + c → 1) with numerical continuation, looking for a fold of cycles. None is expected.

## 8. Pitfalls

- The **claim interval** semantics are odd. PRs claim ["1","1"] for "number of periodic orbits on my box". The problem's quantity is the maximum over the whole region. A maintainer must interpret this, since there is no target.
- Uniqueness must exclude **all** periodic orbits in the positive orthant, not just near the stable one. The a priori region and the crossing-once argument are essential and easy to get wrong. Every periodic orbit must be shown to cross the chosen transversal exactly once.
- Validated integration must enclose the parameters too. Using midpoint parameters does not certify a box.
- b, c are ratios κ3/(κ1−κ4) and κ5/(κ1−κ4). A box in (b, c) is a cone in κ-space; state this clearly.
- Near the Hopf line the cycle shrinks to the equilibrium, so contraction-based certificates degenerate. That region needs a separate normal-form argument.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed.
  - R1: arXiv API (journal ref NARWA 72:103839, 2023) and PDF (Theorem 13 (i)–(vi); "As remarked by Hal Smith, the main open problem …" verbatim; the homogenised system and Bautin).
  - R2: arXiv API and PDF (Theorem 1.1, Proposition 1.2, "The main open problem … Numerical simulations suggest there is only one"); Crossref for the venue.
  - R3: arXiv API and abstract (86 minimal networks; 31 can admit more than one nondegenerate periodic orbit).
  - R4: Zenodo API record (anonymous, v3.1.0-candidate, 2026-10-03, the r0 ≥ 1000 max(a0,b0)²/min(a0,b0) claim, "All-parameter uniqueness … not established").
- Corrections: R2 venue confirmed and added (J. Math. Chem. 50(4):989–995).
- Numeric claims spot-checked: the 86 / 31 network counts; PR #126's box [1999/5000, 2001/5000]², ‖∂P‖∞ ≤ 0.7952, the a priori bounds and the claim [1,1] against the PR digest; the CI states (#126 and #186 evidence failure; #209 and #210 no checks).
- Remaining unverified: the R4 PDF; the Wilhelm–Heinrich 1995/96 papers; the dossier author's scaling derivation (it is standard, and PR #126 uses the same normalisation); all PR certificates.
