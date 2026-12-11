# More than four limit cycles in the Leslie predator–prey model with generalized Holling III response

- **id**: `leslie-holling-iii-limit-cycles` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: open (no open PRs; one withdrawn placeholder PR, #137; nothing in `results.json`, `evidence/` or `notes/`).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The system is
$\dot x = rx(1-x/K) - \dfrac{m x^2 y}{a x^2+bx+1}$, $\dot y = s y\,(1 - \dfrac{y}{hx})$,
on $\{x>0, y\ge0\}$, with $r,K,m,a,s,h>0$ and $b>-2\sqrt a$. Multiplying by $x(ax^2+bx+1)>0$ gives an orbitally equivalent polynomial system.

- **Target**: rational parameters $(r,K,m,a,b,s,h)$ with **at least 5** certified limit cycles in the open quadrant. The record is 4.
- **Secondary target**: **at least 3 stable** cycles. The record is 2.
- **Certificate**: validated Poincaré maps, and/or exact focal values at a weak focus with a Bautin argument. For the stability variant, the checker also encloses the multiplier or the sign of the derivative of the displacement.

Notes on the statement:
- The model and its parameter ranges match Dai–Zhao–Sang [R1] eq. (1.1) exactly (checked).
- "Up to four limit cycles (two of them stable) can surround it [the unique positive equilibrium]" matches [R1] Theorem 1.2 and the text that follows it.
- The open question quoted as "at least three ecologically stable cycles" is in [R1]'s concluding discussion (checked).
- No `target` field: any claim goes to human review.

## 2. State of the art (verified)

- ✅ **Dai–Zhao–Sang [R1]**: arXiv:1806.04401 (12 Jun 2018). Published in Nonlinear Analysis: Real World Applications 50 (2019) 218–239, doi:10.1016/j.nonrwa.2019.04.003 (BL catalogue record; MaRDI lists it as 2020, zbMATH 1432.34064).
  - **Case A** (unique positive equilibrium, $\Delta>0$), Theorem 1.2:
    - The equilibrium is never a centre.
    - It is a weak focus of order **at most 4**. Order exactly 4 occurs for a unique class of parameters $(K_2,a_4,b_2)$ with $b>0$, and there the 4th focal value is negative ($V_9<0$, from the proof, p. 17 of the arXiv version).
    - There are parameters giving $i$ small cycles for $i=1,\dots,4$; with 3 or 4 cycles, two are stable.
    - For $b\le0$ the order is at most 3.
    - Theorem 1.1: if the unique equilibrium is unstable, a stable limit cycle exists.
  - **Case B** (three positive equilibria: one saddle, two anti-saddles):
    - If only one anti-saddle is of centre/focus type, it is a weak focus of order $\le 3$ and 2 cycles can bifurcate (Theorem 1.3). Whether 3 can bifurcate is left open (Remark 1.4).
    - If both are weak foci, both are unstable of order exactly 1 and one cycle bifurcates from each (Theorem 1.5).
    - Simulations show a large stable cycle enclosing both, but the authors "can't prove it".
  - Their conclusion: the maximum number of limit cycles is at least 4, up from at least 2.
  - Open problems they state: prove the big cycle; decide whether 3 cycles can bifurcate from an anti-saddle in case B; ask whether a predator–prey system has at least 3 ecologically stable cycles.
- ✅ **Huang–Ruan–Song [R2]**, J. Differential Equations 257 (2014) 1721–1752, doi:10.1016/j.jde.2014.04.024.
  - With $b>-2\sqrt a$ (non-monotone response when $b<0$): a multiple focus of multiplicity one together with a cusp of codimension 2, and a degenerate focus-type Bogdanov–Takens bifurcation of codimension 3.
  - Numerical phase portraits include "two limit cycles enclosing a hyperbolic positive equilibrium".
- **Consequence (my reading of [R1], not a published statement)**: in case A, local Hopf analysis can never give more than 4 cycles, because the focus order is at most 4.
  - At the order-4 point the 4th focal value is negative, so the outermost small cycle is stable and the equilibrium is stable. Poincaré–Bendixson therefore does not force an extra outer cycle.
  - Hence 5 cycles need (i) at least one large cycle created by a global mechanism, or (ii) the three-equilibrium configuration of case B.
  - Mechanisms for (i) include a saddle-node of cycles far from the equilibrium, homoclinic loops near the codimension-3 Bogdanov–Takens point of [R2], or a cycle surrounding three equilibria.
- My two Dec 2026 searches for "five limit cycles" in this model found nothing. [R1] notes that whether predator–prey systems can have more than 3 cycles was unknown before them. No upper bound is known.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | Y. Dai, Y. Zhao, B. Sang | Four limit cycles in a predator–prey system of Leslie type with generalized Holling type III functional response | 2019 (arXiv 2018) | Nonlinear Anal. RWA 50, 218–239 | https://arxiv.org/abs/1806.04401 ; https://doi.org/10.1016/j.nonrwa.2019.04.003 | Full arXiv text: model (1.1), Theorems 1.1–1.5, Remark 1.4, the proof that order is ≤ 4 and V9 < 0, the concluding open problems. Venue from the BL catalogue record |
| R2 | J. Huang, S. Ruan, J. Song | Bifurcations in a predator–prey system of Leslie type with generalized Holling type III functional response | 2014 | J. Differential Equations 257, 1721–1752 | https://doi.org/10.1016/j.jde.2014.04.024 (author PDF: https://www.math.miami.edu/~ruan/MyPapers/HuangRuanSong-JDE2014.pdf) | Abstract and front matter of the PDF |
| — | C. S. Coleman | Hilbert's 16th problem: how many cycles? (in *Differential Equation Models*, Springer 1983, pp. 279–297) | 1983 | book chapter | ⚠️ unverified, cited via R1 | origin of the "ecologically stable cycles" question |
| — | S.-B. Hsu, T.-W. Huang | (Leslie–Gower / Holling-type global stability) SIAM J. Appl. Math. 55 (1995) | 1995 | | ⚠️ unverified, cited via R1 | |

## 4. Methods tried in the literature, and why they stall

1. **Lyapunov constants at the positive equilibrium plus Bautin** ([R1]).
   - The equilibrium expressions are implicit: $x^*$ is a root of a cubic. [R1] reparametrises so that $E^*=(1,1)$ and then uses real-root isolation and regular chains in Maple to bound the focus order.
   - This stalls at order 4 in case A, which is proved sharp: the variety where $V_3=V_5=V_7=0$ is a single point, at which $V_9<0$.
   - In case B the expressions for $V_3, V_5$ are "extremely complicated", and 3 cycles at one anti-saddle is open.
2. **Simultaneous Hopf at two anti-saddles** ([R1] Theorem 1.5). Gives 1 + 1, plus a numerically observed big stable cycle.
3. **Bogdanov–Takens of codimension 2–3** ([R2]). Unfoldings produce homoclinic loops and one or two cycles, not many.

The structural obstacle is that the model has only 7 parameters, and the scalings $x\to\alpha x$, $y\to\beta y$, $t\to\gamma t$ remove about 3 more. That leaves roughly 4 essential parameters, about the number needed for an order-4 focus. Any 5th cycle must come from global dynamics, which requires validated integration (Route A), not focal algebra.

## 5. Computations, software, code, OEIS

- No public code from [R1] or [R2] that I could find; [R1] used Maple (RealRootIsolate, regular chains).
- [R1] Fig. 1.1 gives float parameters showing a big stable cycle enclosing two unstable ones (case B): $r=1, K=10, m=0.54, a=1.25, b=-1.65, h=1, s=0.4$. This is a good starting point for numerical exploration of large cycles. Their order-4 point has $b>0$, so it lies in case A.
- No OEIS entry.

## 6. History on Left to Solve

- No merged results and no open PRs. *(Corrected by verifier:)* one closed, unmerged PR exists: **#137** (ewre324, 2026-12-11), a cumulative multi-problem branch that added `evidence/leslie-holling-iii-limit-cycles/{README.md,claim.json,run.py}`; its author withdrew it as "a placeholder submission, not a genuine verified solution". It carries no result.

## 7. Suggested first steps for an agent

1. Re-derive [R1]'s normalised polynomial system (their eq. (2.4), with the equilibrium at (1,1)). Implement exact `Fraction` focal values. Reproduce $V_3,V_5,V_7$ and the order-4 point numerically, and check the sign $V_9<0$.
2. Numerically map the large cycles. Using NumPy (non-rigorous), scan the parameters near
   - (a) the order-4 point,
   - (b) [R1] Fig. 1.1 (case B), and
   - (c) the codimension-3 Bogdanov–Takens point of [R2],

   for a **saddle-node of large cycles**, i.e. two large cycles coexisting. A pair of large cycles plus 3–4 small cycles is the most plausible route to 5.
3. Candidate configurations to look for:
   - 4 small (case A, near the order-4 point) + 2 large (a saddle-node pair) = 6;
   - or 3 small + 2 large = 5;
   - or in case B: 2 small around one anti-saddle + 1 around the other + 2 large ones enclosing all three equilibria.
4. Once a numerical candidate exists, certify it:
   - small cycles by exact focal values plus a Bautin rank, or better, by Route A sign changes on a rational transversal at a rational parameter point;
   - large cycles by validated integration of the polynomial system, using interval Taylor in mpmath.
   - Large cycles can have long periods near homoclinic loops; budget the 10 min.
5. For the "3 stable cycles" target: alternating stability in a nest means 3 stable cycles need at least 5 nested cycles, or several nests (around different anti-saddles, or a large one around everything). Case B is the natural setting.

## 8. Pitfalls

- No `target` field: human review.
- The original system is not polynomial. The checker clears denominators by multiplying by $x(ax^2+bx+1)$, which must be certified positive on the region. When $b<0$, check $ax^2+bx+1>0$ exactly; it holds iff $b>-2\sqrt a$, so use $b^2<4a$ exactly with rationals.
- Cycles must lie in $x>0, y>0$. The predator nullcline $y=hx$ passes through the origin, where the vector field is singular in the original form. Large cycles near the origin need care.
- [R1]'s "order at most 4" bounds only small cycles from the unique equilibrium. It is not an upper bound on the total number of cycles. Do not misquote it as "the maximum is 4".
- Stability must be certified strictly (multiplier enclosure < 1, or sign of $d'(s)$), not inferred from alternation alone, unless the nesting argument is made rigorous.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 2 of 2 tabled references confirmed (the two ⚠️ citation-only rows were left as is). R1 arXiv:1806.04401 metadata and Crossref (NARWA 50 (2019) 218–239, Dai–Zhao–Sang); PDF: Theorems 1.1–1.5, Remark 1.4, b ≤ 0 discussion after Thm 1.2, "V9(K2, a4, b2) < 0" in the proof, Fig. 1.1 parameters r = 1, K = 10, m = 0.54, a = 1.25, b = −1.65, h = 1, s = 0.4, Coleman [3] and the "at least three ecologically stable" question — all confirmed. R2 Crossref (JDE 257(6):1721–1752, 2014, Huang–Ruan–Song).
- Corrections: §6 and the status line said no PRs touch this id; the PR dump shows withdrawn placeholder PR #137 (ewre324). Fixed.
- Numeric claims spot-checked: Fig. 1.1 parameters; venue/year data.
- Remaining unverified: Coleman (1983) and Hsu–Huang (1995) citations; R2 body (only metadata checked); "no upper bound known" (absence claim).
