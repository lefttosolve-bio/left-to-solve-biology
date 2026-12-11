# Chemical Hilbert numbers: limit cycles in two-species mass-action reaction networks

- **id**: `planar-mass-action-hilbert-number` · **challenge**: gene-regulation-signalling · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (4 PRs, none merged; 3 open, 1 closed placeholder). The open PRs claim M(3) ≥ 5, W(3) ≥ 9 and W(3) ≥ 4, which would all beat the target 4. None was independently verified here.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Two-species mass-action systems ẋ = f(x, y), ẏ = g(x, y) on R²_{>0}. The classes follow Craciun–Erban [R1]:
- **S_n**: all reactions have order ≤ n (reactant complex αX + βY with α + β ≤ n). Equivalently, polynomial systems of degree ≤ n with no negative cross-effect: every negative monomial of f is divisible by x, and every negative monomial of g by y.
- **M_n**: reactant **and** product complexes have ≤ n molecules.
- **W_n**: the weakly reversible members of M_n.

S(n), M(n) and W(n) are the maximum numbers of limit cycles in the open quadrant.

Question: give an explicit network with rational rates and ≥ 4 limit cycles in R²_{>0}, either
- (a) of order ≤ 2, giving S(2) ≥ 4; or
- (b) at most trimolecular, giving M(3) ≥ 4, or W(3) ≥ 4 if it is also weakly reversible.

Record (per the problem file and [R1] Table 1): S(2) ≥ 3, M(3) ≥ 3, W(3) ≥ 3.

The problem file has **no `target`**. The quantity is an integer N together with a class.

Notes on the statement:
- The definitions match [R1].
- [R1]'s Lemma 6 proof has a typo, "M(4) ≥ S(3) ≥ 3". It should read ≥ 6, which is what Table 1 says.
- Options (a) and (b) are very different in difficulty:
  - (a) S(2) ≥ 4 means quadratic systems with no negative cross-effect. That is a real constraint on top of Shi's H(2) ≥ 4.
  - (b) M(3) ≥ 4 is a local Bautin question for cubic fields satisfying sign constraints at an interior equilibrium. It looks much easier, which explains the open PRs.

## 2. State of the art (verified)

- ✅ Craciun–Erban [R1] (arXiv 2406.05057 v2, Apr 2025; published J. Math. Biol. 90(6):64, 2025, doi:10.1007/s00285-025-02221-0, PMC12098472, per Europe PMC). Table 1 reads:

  | n | W(n) | M(n) | S(n) | H(n) |
  |---|---|---|---|---|
  | 2 | = 0 | = 0 | ≥ 3 | ≥ 4 |
  | 3 | ≥ 3 | ≥ 3 | ≥ 6 | ≥ 13 |
  | 4 | ≥ 6 | ≥ 6 | ≥ 13 | ≥ 28 |

  - Lemma 5: M(2) = W(2) = 0 (Póta; Tyson–Light; Schuman–Tóth).
  - Lemma 6 sources:
    - S(2) ≥ 3 is due to Escher (Chem. Phys. 63:337, 1981).
    - S(3) ≥ 6 comes from Lloyd–Pearson–Sáez–Szántó, a cubic Kolmogorov system with six limit cycles (2002).
    - S(4) ≥ 13 comes from Carvalho–da Cruz–Gouveia (Chaos Solitons Fractals 175, 2023).
    - M(3) ≥ S(2) via Lemma 4(c), the inequality S(n) ≤ M(n+1).
    - W(3) ≥ 3 follows by adding tiny reverse reactions, since hyperbolic cycles persist.
  - Discussion: "it remains an open question whether a cubic weakly reversible system can have an algebraic limit cycle".
  - They construct 4 **stable algebraic** limit cycles from a quartic with 4 ovals, but in a higher class: S^a(4) ≥ 3 and H^a(4) ≥ 4, per Lemma 10.
- ✅ Boros–Hofbauer [R2] (EJQTDE 2022, no. 42): mass-conserving deficiency-one systems with 2-D stoichiometric subspace and two or three limit cycles (MATCONT numerics). These are trimolecular and tetramolecular examples. Bimolecular networks with a two-dimensional stoichiometric subspace admit no limit cycle.
- ✅ Banaji–Boros–Hofbauer [R3] (arXiv 2406.13451; Nonlinear Dyn. 112:21425, 2024) characterise the generic bifurcations of positive equilibria in planar quadratic networks with ≤ 4 reactions and product molecularity ≤ 3: fold, Andronov–Hopf, Bogdanov–Takens, Bautin.
- ✅ Web search on 2026-12-11 found no published improvement of S(2), M(3) or W(3) beyond Table 1.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | G. Craciun, R. Erban | Planar chemical reaction systems with algebraic and non-algebraic limit cycles | 2025 | J. Math. Biol. 90(6):64, doi:10.1007/s00285-025-02221-0 (PMC12098472) | arXiv:2406.05057 | full text: Table 1, Lemmas 5, 6, 10, Discussion, refs [27–30] |
| R2 | B. Boros, J. Hofbauer | Limit cycles in mass-conserving deficiency-one mass-action systems | 2022 | EJQTDE 2022(42):1–18 | arXiv:2202.10406, doi:10.14232/ejqtde.2022.1.42 | abstract |
| R3 | M. Banaji, B. Boros, J. Hofbauer | Bifurcations in planar, quadratic mass-action networks with few reactions and low molecularity | 2024 | Nonlinear Dyn. 112:21425–21448 | arXiv:2406.13451, doi:10.1007/s11071-024-10068-1 | search-result abstract and bibliographic data |
| R4 | C. Escher | Bifurcation and coexistence of several limit cycles in models of open two-variable quadratic mass-action systems | 1981 | Chem. Phys. 63:337–348 | doi:10.1016/0301-0104(81)87009-7 | ⚠️ only as cited in R1; metadata confirmed via Crossref (second agent), body not read |

## 4. Methods tried in the literature, and why they stall

- **Lemma 1 of [R1]**: multiplying a polynomial field by xy, or by a positive monomial, makes it "chemical" but raises the degree by 2. This is why S(n) bounds are inherited from Kolmogorov systems of degree n.
- **S(2)**: Escher's 3 cycles come from quadratic models of open two-variable systems. Shi's 4-cycle quadratic system has (3,1) distribution and needs two foci. In the positive quadrant, with no negative cross-effect, the sign constraints restrict where foci can sit. No 4-cycle example is known.
- **M(3)/W(3)**: the published bound 3 is inherited from S(2), not from any direct trimolecular construction. The direct route, a **Bautin bifurcation at a weak focus at (1, 1)**, has apparently not been published for the trimolecular class. Near an interior point, the cross-effect and molecularity constraints are open conditions on the rate constants, so local cyclicity results for cubic fields can transfer if the needed coefficient perturbations are realisable by positive rates. This is what the LtS PRs exploit.
- **Numerics** (MATCONT) [R2]: these give convincing but non-rigorous counts.

## 5. Computations, software, code, OEIS

- Focal-value (Lyapunov-quantity) computation over Q is easy in pure Python: build a polynomial Lyapunov function degree by degree. PRs #99 and #229 do this.
- Certification route: show η_1 = … = η_{k−1} = 0 and η_k ≠ 0 at an exact (or Krawczyk-enclosed) parameter point, and show that the Jacobian of (trace, η_1, …, η_{k−1}) with respect to k free rate parameters has full rank. Then Bautin gives k small cycles.
- Alternative: an explicit rigorous Poincaré displacement on a section, as in PR #109.
- OEIS: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open** (all claims not independently verified here):
  - **#99** (chambersmason-1): **M(3) ≥ 5**, claim [5,5]. Not weakly reversible.
    - A 27-reaction trimolecular network with a weak focus of order 5 at (1, 1).
    - η_1..η_4 are exact rational polynomials in 4 unknown cubic coefficients. A Krawczyk test proves a nondegenerate common zero in a 1e-30 box, and the enclosure gives η_5 ≈ −1.634.
    - The trace perturbation λ(x−1) is added as a 5th parameter.
    - CI: route success, evidence failure (status 3 expected, since there is no target).
  - **#109** (sobrien032-1): **W(3) ≥ 9**, claim [9,9].
    - 15 reversible pairs (30 rates, decimals) on all 10 complexes of the trimolecular simplex, so it is weakly reversible.
    - A rigorous displacement argument: a polynomial Lyapunov-type H up to degree 22, with sign changes of the return displacement at s = j ± 1e-3 for j = 1..9, at radius ~1e-7 around (1, 1).
    - CI: evidence failure (as above).
  - **#229** (rterzini-1): **W(3) ≥ 4**, claim [4,4]. A 23-reaction weakly reversible network with integer rates, an order-4 weak focus, and two 4×4 unfolding Jacobians with nonzero exact determinants. It argues existence of a rational rate vector (not exhibited) with 4 hyperbolic cycles. No CI checks recorded.
- **Closed**: #155 (ewre324): placeholder, withdrawn.
- **Conflicts / notes.** The three claims are mutually consistent; W(3) ≥ 9 would imply M(3) ≥ 9.
  - #99 and #229 prove existence via Bautin's theorem near a point, not with explicit rates having N cycles. The problem says "exhibit an explicit … network with rational rate constants", so a maintainer must decide whether an existence argument suffices.
  - #109 is the only one with explicit rates and a direct count.

## 7. Suggested first steps for an agent

1. **Review rather than duplicate.** Re-derive PR #109's vector field from its reaction table with your own code. Check:
   - molecularity ≤ 3;
   - weak reversibility, i.e. one strongly connected component;
   - the focal values at (1, 1) to high precision with mpmath, which should be nearly zero up to order 9;
   - the sign of the return displacement at a few radii with a high-precision Taylor integrator.

   At radius 1e-7 the displacement is about ε^20 (claimed), so you need 300+ digits.
2. If you want a cleaner certificate for M(3) or W(3) ≥ 4: take an exact weak focus of order 4 with rational data and full-rank unfolding, then **exhibit** explicit rational perturbations. Certify the 4 cycles by sign changes of a validated displacement map. This avoids the "existence only" objection.
3. The genuinely open, harder target is **S(2) ≥ 4**: quadratic, order ≤ 2, products unrestricted. Start from Shi-type (3,1) quadratic systems and search for affine images placing both foci in R²_{>0} with the cross-effect sign pattern satisfied. Coefficients of 1, y, y² in f and of 1, x, x² in g must be ≥ 0.

## 8. Pitfalls

- There is **no `target`** field, so claims exit 3 and show as a red evidence check. A maintainer reads run.py.
- The classes differ:
  - S_n restricts only the **reactant** order.
  - M_n restricts reactant **and product** molecularity. For example, 3X → 4X is not trimolecular.
  - W_n additionally needs weak reversibility of the reaction graph you submit, not of some equivalent network.
  - Many vector fields have several network realisations, and the claim is about the network you give.
- Limit cycles must lie in the **open** quadrant. Small cycles around (1, 1) qualify. Cycles crossing the axes do not.
- Bautin arguments give cycles for parameters *near* the weak focus. Exhibiting rational rates needs either explicit perturbation with validated counting, or an accepted density argument.
- Floating-point focal values are worthless at order ≥ 4 because of catastrophic cancellation. Use exact or interval arithmetic.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed.
  - R1 via the arXiv API and the v2 PDF: Table 1, the Lemma 6 typo "M(4) ≥ S(3) ≥ 3", Lemma 10, and the Discussion quote.
  - R2 and R3 via the arXiv API (journal refs and abstracts match).
  - R4 via Crossref (Chem. Phys. 63:337–348, 1981).
- Corrections: R1 is published, not just "accepted": J. Math. Biol. 90(6):64 (2025), doi:10.1007/s00285-025-02221-0 (per Europe PMC). I also added R4's DOI.
- Numeric claims spot-checked: the Table 1 entries; the H(2), H(3) and H(4) bounds; PR #99's "27-reaction" and [5, 5] claim. PRs #99, #109, #229 and #155 match the digest.
- Remaining unverified: all three PR certificates (#99 Krawczyk, #109 displacement, #229 Bautin).
