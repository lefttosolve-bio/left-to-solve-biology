# Hilbert number of planar cubic Kolmogorov (generalized Lotka–Volterra) systems

- **id**: `cubic-kolmogorov-hilbert-number` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (4 PRs, none merged). Three are open, #134, #193 and #231; one is a withdrawn placeholder, #152. Nothing is in `results.json`, `evidence/` or `notes/` for this id.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

A degree-$n$ Kolmogorov system is $\dot x = x\,p(x,y)$, $\dot y = y\,q(x,y)$ with $\deg p,\deg q\le n-1$. $H_K(n)$ is the maximum number of limit cycles in the open first quadrant.

- **Main question**: explicit $p,q\in\mathbb{Q}[x,y]$ of degree $\le 2$ (so $n=3$) with **at least 7** limit cycles in $\{x>0,y>0\}$. The record is 6.
- **Also counts as progress**: beating $H_K(4)\ge 13$ or $H_K(5)\ge 28$.
- **Certificate** (verify_note), by either route:
  - Route A: a validated Poincaré map on rational transversals.
  - Route B: "an unperturbed system with a weak focus of order k at a rational (or algebraic) point of the open quadrant (exact focal values $L_1=\dots=L_{k-1}=0$, $L_k\ne 0$)", plus a full-rank Jacobian of $(L_0..L_{k-1})$, recomputed "in exact arithmetic".
- **Run time** must be under 10 min.

Ambiguities:
- **Rational coefficients versus an algebraic focus.** The verify_note says "the submission gives exact rational coefficients of p and q". Route B speaks of a focus at a rational or algebraic *point* and asks for exact arithmetic. A weak focus of high order generally occurs at algebraic, not rational, coefficients.
  - All three open PRs certify an algebraic unperturbed system enclosed by Krawczyk in a tiny box. They then argue that rational 7-cycle (or 14-cycle) systems exist by openness. None writes one down.
  - This does not literally meet "explicit polynomials in $\mathbb{Q}[x,y]$". A maintainer has to rule on it. PR #193 raises the point itself.
- **$H_K$ versus $M_K$.**
  - $M_K(n)$ (Carvalho–da Cruz–Gouveia) counts small-amplitude cycles from one equilibrium.
  - $H_K(n)$ counts all cycles in the quadrant, including cycles around several foci and large cycles.
  - The problem's record 6 is for $H_K(3)$. So 7 cycles may combine nests around two foci, as in PR #193 (6 + 1).
- **No `target` field.** The problem has no machine-readable `target`, so claims always go to human review (exit 3 of `tools/biology_claim.py`).

## 2. State of the art (verified)

- ✅ **$H_K(3)\ge 6$, Lloyd–Pearson–Sáez–Szántó**, "A cubic Kolmogorov system with six limit cycles", Comput. Math. Appl., doi:10.1016/S0898-1221(02)00161-X [R3].
  - The zbMATH/MaRDI review says that in the class studied "at most six small amplitude limit cycles can bifurcate" from a first-quadrant singular point. Focal values were computed with Reduce and Maple.
  - Note: the MaRDI record gives the publication date as 2004. Crossref (checked by the second agent) resolves the DOI to Comput. Math. Appl. **44(3–4):445–455, 2002**.
- ✅ **Another cubic example with $M_K(3)\ge 6$, plus $M_K(4)\ge 13$ and $M_K(5)\ge 22$**: Carvalho–da Cruz–Gouveia, arXiv:2304.05111 (Apr 2023, v1 only, no journal ref on arXiv) [R1]; published as Chaos Solitons Fractals 175 (2023) 113937, doi:10.1016/j.chaos.2023.113937 (Crossref; also so cited in [R2]).
- ✅ **Gasull–Santana, "Limit cycles and invariant algebraic curves", arXiv:2510.11705v2 (22 Dec 2025)** [R2], table of $H_K(n)$:
  - $H_K(1)=H_K(2)=0$ (Bautin; Coppel).
  - $H_K(3)\ge 6$ [R3].
  - $H_K(4)\ge 13$ [R1]; their own construction also gives 13, but not nested.
  - $H_K(5)\ge28$, $H_K(6)\ge37$, $H_K(7)\ge53$, $H_K(8)\ge74$. (The $H_K$ table of [R2] stops at $n=8$; $H_K(9..11)\ge 96, 120, 142$ follow from the lemma below and the $H(n)$ table of [R2], $H(8..10)\ge96,120,142$, but are not printed in the $H_K$ table.)
  - Growth is $O(n^2\ln n)$.
  - **Key lemma (credited to Pleşa)**: $H_K(n)\ge H(n-1)$, where $H$ is the ordinary Hilbert number. Take a degree-$(n-1)$ system with its cycles in a ball. Multiply by $(1+\mu x)$ and $(1+\mu y)$ to create invariant lines far away, then translate so the lines become the axes.
  - For $n=3$ this gives only $H_K(3)\ge H(2)\ge 4$. So the cubic record 6 comes from genuinely Kolmogorov constructions, not from this lemma.
- No finite upper bound on $H_K(n)$ is known for $n\ge3$. This is consistent with the problem file; even $H(2)<\infty$ is open, as noted in [R2].
- My Dec 2026 search for a planar cubic Kolmogorov system with 7 cycles found none in the literature. arXiv:2611.29524 cites a 3D cubic Kolmogorov system with eight small cycles: Lu–Wang–Huang–Wang, J. Appl. Anal. Comput. 15 (2025) 354–372, ⚠️ seen only in that reference list. It is three-dimensional and does not apply.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | Y. R. Carvalho, L. P. C. da Cruz, L. F. S. Gouveia | New lower bound for the Hilbert number in low degree Kolmogorov systems | 2023 | arXiv:2304.05111; Chaos Solitons Fractals 175 (2023) 113937, doi:10.1016/j.chaos.2023.113937 | https://arxiv.org/abs/2304.05111 | Abstract page: $M_K(3)\ge6$ (new example), $M_K(4)\ge13$, $M_K(5)\ge22$, single version, no journal ref |
| R2 | A. Gasull, P. Santana | Limit cycles and invariant algebraic curves | 2025 | arXiv:2510.11705v2; Commun. Pure Appl. Anal. (2026), doi:10.3934/cpaa.2026012 (per arXiv/Crossref) | https://arxiv.org/html/2510.11705v2 | HTML: table of $H_K(n)$ bounds with attributions, the lemma $H_K(n)\ge H(n-1)$, the remark on nested cycles |
| R3 | N. G. Lloyd, J. M. Pearson, E. Sáez, I. Szántó | A cubic Kolmogorov system with six limit cycles | 2002 | Comput. Math. Appl. 44(3–4):445–455 (Crossref) | https://doi.org/10.1016/S0898-1221(02)00161-X | MaRDI record (https://portal.mardi4nfdi.de/wiki/Publication:1886481): authors, DOI, review text; the paper itself was not opened |

## 4. Methods tried in the literature, and why they stall

1. **Bautin / Lyapunov-constant method at one weak focus** ([R1], [R3]).
   - Put the equilibrium at (1,1).
   - Parameter count, my own and unverified: 12 coefficients, minus 2 for the equilibrium at (1,1), minus 1 for the time scale, leaves 9 parameters, one of which is the trace.
   - The record of order 6 suggests the focal values become dependent early. Large centre components exist: Darboux-integrable, reversible and Lotka–Volterra-type centres.
   - The stall is computational, from swelling focal values, plus structural, from the centre variety.
2. **Several foci.**
   - Cubic Kolmogorov systems can have up to 4 equilibria in the open quadrant (the intersection of two conics).
   - Splitting small cycles between two weak foci (for example 6 + 1, or 5 + 2) is the natural route to 7 for $H_K$.
   - The constraint is that the linear conditions (equilibrium and trace at both points) consume parameters.
3. **Perturbing a centre (Christopher's method, Melnikov/averaging)** for families with many parameters. It is used for quartic and quintic Kolmogorov systems in [R1] and [R2].
4. **Embedding ordinary polynomial systems** ($H_K(n)\ge H(n-1)$, [R2]). This is weak for $n=3$ because $H(2)$ is only known to be $\ge4$, but it is strong for $n\ge5$. To beat $H_K(5)\ge28$ you would have to beat $H(4)\ge28$ or find a genuinely Kolmogorov quintic construction.

## 5. Computations, software, code, OEIS

- I have no public code repository for [R1] or [R3] to point to.
- Useful structural facts:
  - The axes are invariant, so the open quadrant is invariant.
  - Equilibria in the open quadrant are common zeros of the two conics $p=q=0$.
  - At an interior equilibrium the Jacobian is $\mathrm{diag}(x,y)\cdot\nabla(p,q)$.
- No OEIS entry.

## 6. History on Left to Solve

- **Merged results**: none.
- **Open PRs** (all Route B with an algebraic, not rational, unperturbed system):
  - **#193 (vgeller) claims $H_K(3)\ge7$, not independently verified.**
    - Construction: an order-6 weak focus at A = (1,1) plus an order-1 weak focus at B = (103/40, 107/125). The full-rank Jacobian of $(\eta_1(A), \eta_3..\eta_{11}(A), \mathrm{tr}(B))$ has rank 7.
    - The unperturbed system is algebraic, isolated in a box of radius $10^{-20}$.
    - It cross-checks focal values with an independent polar-coordinate computation in 60 digits.
    - The README flags the "explicit rational" issue to maintainers. No CI checks were recorded.
  - **#231 (rterzini) claims $H_K(3)\ge M_K(3)\ge7$, not independently verified.**
    - Construction: an **order-7** weak focus at (1,1) in a 6-parameter subfamily whose linear part is fixed to the rotation $[[0,-1],[1,0]]$, plus the trace parameter. The box radius is $10^{-65}$ and the code uses `mpmath.iv` at 120 digits.
    - Its theorem statement says "explicit rational polynomials", yet the body only proves existence by openness. The wording is internally inconsistent.
    - If correct it would also beat $M_K(3)\ge6$ from one equilibrium, a stronger statement than #193's.
    - No CI checks were recorded.
  - **#134 (AkiRA-COM-FP) claims $H_K(4)\ge M_K(4)\ge14$ for quartics, not independently verified.**
    - Construction: an order-14 algebraic weak focus, 15 coefficients in a box of radius $10^{-65}$, `Decimal` intervals. Route 2 uses a Darboux centre plus unfolding.
    - CI: route success, evidence failure, check and tests skipped. The failure reason is not visible; possibly the "no target" exit 3, but I could not confirm this.
- **Closed unmerged**: #152 (ewre324), withdrawn as a placeholder. Other ewre324 PRs carry files for this id from a cumulative branch and are ignored here.
- **Duplication and conflict**:
  - #193 and #231 both target 7 for $n=3$ with different constructions (6+1 versus 7 at one point). They do not conflict, but at most one needs review if either is accepted.
  - #231's order-7 claim implies the focal values $L_1..L_6$ are independent on a 6-dimensional slice. That is plausible but goes beyond [R1] and [R3]. A reviewer should independently recompute $L_7\ne0$ at the claimed point.

## 7. Suggested first steps for an agent

1. **Settle the rationality issue first**, if you want an auto-checkable result: produce an explicit rational system together with a Route-A certificate (validated return maps). Starting from #193's algebraic system:
   - perturb to a rational point with the sign pattern $|\eta_3|\ll|\eta_5|\ll\dots$;
   - certify the sign changes of $P(s)-s$ on nested rational transversal intervals.
   - The cycles will be tiny, which requires high precision, but Route A only needs sign changes, not Krawczyk on each cycle.
2. Implement focal values for planar systems in exact `Fraction` arithmetic, using the standard first-integral recursion. Test it on the Lotka–Volterra centre and on [R3]'s system before trusting it.
3. To go beyond 7, explore the configurations below. A Darboux-integrable centre with an invariant line gives a reference point for the centre-unfolding (Christopher) method.
   - two weak foci of orders 6 + 2, or 5 + 3;
   - a high-order focus plus a large cycle surrounding several equilibria.
4. For $n=4$ (record 13): note that [R2] observes the 13 cycles of [R1] are nested. Any 14-cycle claim (#134) should be checked against the expected maximal weak-focus order for quartic Kolmogorov families.

## 8. Pitfalls

- No `target` field: human review is unavoidable.
- "Explicit rational $p,q$" is in the question. An algebraic focus plus openness is an existence proof, not an explicit system.
- A centre is not a weak focus. Points on the centre variety (all $L_k=0$) yield no information from local focal values. Certify $L_k\ne0$ with an interval that excludes 0.
- Focal-value normalisations differ by positive factors and by mixing in lower $L_j$. Rank statements are invariant, but sign statements need a consistent normalisation.
- The cycles must lie in the open quadrant. With a focus at (1,1) the small cycles are fine, but large cycles must be shown not to touch the axes.
- $H_K(3)\ge7$ via cycles around two foci does not improve $M_K(3)$. Do not over-claim.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed. Corrections: R1 is published (Chaos Solitons Fractals 175, 2023, 113937); R2 has a journal DOI (CPAA, 2026); R3's volume/pages resolved (CMA 44(3–4):445–455, 2002), removing the 2002/2004 ambiguity.
- Numeric claims spot-checked: R1 abstract M_K(3) ≥ 6 (new example), M_K(4) ≥ 13, M_K(5) ≥ 22 ✅. R2 v2 PDF: H_K table 0, 0, 6, 13, 28, 37, 53, 74 for n = 1..8, O(n² ln n) ✅; H_K(n) ≥ H(n−1) credited to Pleşa ✅; "the 13 limit cycles given in [3] are nested, the 13 given by our approach are not nested" ✅. Correction: H_K(9..11) ≥ 96, 120, 142 are implied by the lemma and the H(n) row, not printed in the H_K table (wording fixed). arXiv:2611.29524 does mention "eight small cycles in a cubic noncompetitive Kolmogorov" system ✅.
- PR history: digest shows #193, #231 (open, no checks), #134 (route ✔ / evidence ✘), #152 placeholder ✅; no results.json entry ✅.
- Remaining unverified: the PR constructions (#193, #231, #134); the parameter count in §4.
