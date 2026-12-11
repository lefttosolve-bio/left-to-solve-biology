# Vaccinating against an outbreak on the hexagonal grid: can one vaccination per turn contain it?

- **id**: `hexagonal-grid-firefighter-one-per-turn` · **challenge**: epidemics · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. Two competing Lean statements are open (#35, #81); no proof and no strategy has been submitted; nothing is merged.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The firefighter game on the infinite hexagonal (honeycomb) grid, which is 3-regular:
- The fire starts at one vertex.
- Each turn the defender protects one non-burning vertex. Then the fire spreads to every unprotected neighbour of a burning vertex.
- The grid is *1-containable* if some strategy stops the spread after finitely many turns.

**Question.** Decide 1-containability.
- **Yes** would be shown by a finite certificate: an explicit protection sequence, checked by simulation.
- **No** needs a Lean proof (Messinger's conjecture, Conjecture 5 of Gavenčiak–Kratochvíl–Prałat).
- Partial progress accepted by the problem: a Lean proof that one firefighter cannot contain within T turns, for large explicit T; or a strategy beating the 2/3 surviving rate.

**Remarks and possible errors in the statement.**
- The problem file calls Messinger's 2004 work a **PhD thesis**. Dean et al. [R2, ref. 8] cite it as "M. Messinger. Firefighting on infinite grids. **Master's thesis**, Dalhousie University, 2004." This is a minor attribution error.
- GKP [R1] state Conjecture 5 without attributing it to Messinger. The attribution to Messinger comes from Dean et al. [R2, §1.1].
- Turn conventions differ. Dean et al. put the fire on turn 1 and let firefighters act on even turns. The problem's "protect then spread" order matches GKP and Dean et al. (the defender moves first after ignition).
- Contract mismatch: a positive answer is described as a "certified computation", but the problem is `lean`. A strategy submission would go to a maintainer, not to automerge.

## 2. State of the art (verified)

- ✅ **GKP Theorem 3** [R1]: the surviving rate ρ(G_hex) ≥ 2/3.
  - In the same theorem: with one extra protected vertex at times t₁ and t₂ (t₁ = t₂ allowed), the fire is contained, and the strategy need not know t₁, t₂ in advance.
- ✅ **GKP Theorem 4:** there is a universal c < 1 such that, from finitely many burning vertices, one firefighter can confine the fire after turn T to the ball of radius c·T around some v₀. In words, the fire can be slowed by a constant factor.
- ✅ **GKP Conjecture 5:** "If a fire breaks out on the hexagonal grid, one firefighter does not suffice to contain the fire."
- ✅ **Dean–English–Huang–Krueger–Lee–Mizrahi–Wheaton-Werle**, Theorem 1.2 [R2]: one extra firefighter on a **single** turn suffices to contain the fire.
  - Hence the conjecture, if true, is sharp.
  - The abstract says: "It is not known if the hexagonal grid is 1-containable."
  - Published in Discrete Appl. Math. 305 (2021) 16–22, doi:10.1016/j.dam.2021.08.031 (Crossref).
  - The arXiv version includes a full pseudocode implementation of the one-extra strategy (Appendix, "Algorithm 2").
- ✅ **Related, settled cases** (Feldheim–Hod [R3], §1.1, and abstract):
  - Z^2 with f ≡ 1 cannot be contained (Wang–Moeller); f ≡ 2 contains it in 8 turns.
  - In Z^d, d ≥ 3, f ≡ 2d − 2 cannot contain and 2d − 1 can (Develin–Hartke).
  - Feldheim–Hod give tight bounds for the Cartesian and strong planar grids ("3/2 firefighters are not enough"), resolving two conjectures of Ng and Raff.
- ✅ All orientations of the hexagonal grid are 1-containable (MacGillivray–Redlin 2020, as cited in [R2]). I did not open that paper.
- ✅ **No resolution 2022–2026 found.** Searches on 2026-12-11 found only the 2022 distance-restricted variant, arXiv:2204.01908 (Burgess–Marcoux–Pike), which is not this problem.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | T. Gavenčiak, J. Kratochvíl, P. Prałat | Firefighting on square, hexagonal, and triangular grids | 2014 | Discrete Math. 337:142–155; arXiv:1305.7076 | doi:10.1016/j.disc.2014.06.020 | PDF: Thm 3 (≥ 2/3 and two extra vertices), Thm 4 (slow-down), Conj. 5; triangular-grid discussion; venue via Crossref |
| R2 | A. Dean, S. English, T. Huang, R. A. Krueger, A. Lee, M. Mizrahi, C. Wheaton-Werle | Firefighting on the hexagonal grid (arXiv title: … and on Infinite Trees) | 2021 | Discrete Appl. Math. 305:16–22; arXiv:2010.05060 | doi:10.1016/j.dam.2021.08.031 | PDF v2: abstract, Thm 1.1, Thm 1.2, ref. [8] Messinger = Master's thesis; Appendix algorithm |
| R3 | O. N. Feldheim, R. Hod | 3/2 firefighters are not enough | 2013 | Discrete Appl. Math. 161:301–306; arXiv:1005.1694 | https://arxiv.org/abs/1005.1694 | abstract; §1.1 previous results (Wang–Moeller, Fogarty, Messinger, Develin–Hartke) |
| R4 | A. Burgess, J. Marcoux, D. Pike | Firefighting with a Distance-Based Restriction | 2022 | arXiv:2204.01908 | https://arxiv.org/abs/2204.01908 | metadata only (a variant, not a resolution) |

Not opened: Messinger's 2004 thesis; Develin–Hartke; Wang–Moeller; MacGillivray–Redlin.

## 4. Methods tried in the literature, and why they stall

- **Ray / wall building (GKP, Dean et al.).** One firefighter per turn builds two rays (walls) while the fire front advances. In the hexagonal grid the front grows by about one vertex per turn per direction, so the walls lag behind by a bounded amount. A single extra vertex closes the gap; without it, no known strategy catches up.
- **Potential/counting arguments for impossibility** work on Z^2 (Wang–Moeller) and Z^d (Develin–Hartke).
  - The rough idea is that the boundary of the burnt set grows faster than protection can cover it.
  - On the hexagonal grid the boundary growth just barely matches one protection per turn. GKP's Theorem 4 even slows the fire, so simple counting cannot prove impossibility.
  - GKP note that the analogous triangular-grid "impossibility" proof by Fogarty is flawed: |N⁺(A)| ≥ |A| + 2 fails for single vertices.
- **Computer search** over strategies is exponential. Any impossibility proof must handle arbitrarily long games, so it needs an invariant, not a search.

## 5. Computations, software, code, OEIS

- [R2] gives pseudocode (Appendix, Algorithm 2) of a containment strategy using one extra firefighter. It is a good basis for a simulator.
- A convenient coordinate model is the brick-wall representation on Z^2: (x, y) ~ (x ± 1, y), and (x, y) ~ (x, y + 1) if x + y is even, (x, y − 1) if odd. Verify bipartiteness and 3-regularity before use.
- No repository, finite-horizon computation or OEIS entry found.

## 6. History on Left to Solve

No merged results. Open PRs (statements only):
- **#35** (theopavlove): `theorem … statement : ¬ OneContainable`.
  - `Point = ℤ × ℤ` with a brick-wall `Adj`.
  - `infected p (t+1) = (infected p t ∪ N(infected p t)) \ vaccinated p (t+1)`.
  - `Wins p := (∀ t, p t ∉ infected p t) ∧ ∃ T, ∀ t ≥ T, infected p (t+1) = infected p t`.
  - CI: route ✔, check ✔.
- **#81** (gabriellignelli): the same conjecture with a 3-coordinate (i, j, ε) encoding of the two triangular sublattices.
  - Strategies are functions of the turn and the current sets; protecting an infected vertex has no effect.
  - CI: route ✔, check ✔.
- **Closed:** ewre324 #171, a cumulative placeholder branch, withdrawn. Ignore the other ewre324 PRs.
- **Duplication:** two statement encodings of the same conjecture; a reviewer should pick one.
  - Check that `Adj` really is the honeycomb lattice: 3-regular, bipartite, hexagonal faces.
  - Check that adaptivity is irrelevant. The game is deterministic, so open-loop sequences suffice; #35's `p : ℕ → Point` is fine.

## 7. Suggested first steps for an agent

1. **Formaliser / reviewer:** verify that the `Adj` of #35 or #81 is the honeycomb lattice. A good test is a Lean lemma that every vertex has exactly 3 neighbours and that the graph has no odd cycles.
2. **Partial progress that is realistic in Lean:** "no strategy contains the fire within T turns" for explicit T.
   - This is a finite game, but brute force grows fast. Instead, prove that a burnt-set boundary invariant (number of unprotected boundary vertices ≥ 1) is maintained for t ≤ T.
   - Or use `decide` on a symmetry-reduced game tree for small T (≤ 6?), and record T.
3. **Positive direction (if someone believes it):** implement Dean et al.'s Algorithm 2 and try to remove the extra firefighter by local search over the first ~20 moves. The literature strongly expects failure.
4. **Surviving-rate improvement** (> 2/3) is listed as partial progress. It needs a rigorous definition for infinite graphs (GKP §3) and a proof, not a simulation.

## 8. Pitfalls

- **Turn order and parity conventions** (protect-then-spread; who moves first) change T by one. Fix them in the statement.
- **Containment means** the burnt set stops growing for good, not that it becomes temporarily stuck. With protect-then-spread these coincide once all boundary neighbours are protected.
- **A strategy that depends on the whole history** is equivalent to an open-loop sequence here, since the game is deterministic. Do not over-engineer the statement.
- **Do not rely on Fogarty's triangular-grid argument**; GKP show it is flawed.
- **Contract.** A finite-strategy certificate would need a maintainer, because the contract is `lean`, not `certified`.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed. R1 arXiv:1305.7076 + Crossref (Discrete Math. 337 (2014) 142–155); PDF: Thm 3 (ρ ≥ 2/3; two extra vertices at t₁ ≤ t₂, possibly equal, not known in advance), Thm 4 (universal c < 1), Conj. 5 (verbatim), Fogarty flaw (|N⁺(A)| ≥ |A| + 2 fails for A = {v}) all present. R2 arXiv:2010.05060 + Crossref (DAM 305 (2021) 16–22); PDF: "It is not known if the hexagonal grid is 1-containable", Thm 1.2, ref. [8] Messinger = Master's thesis (Dalhousie, 2004), Appendix Algorithm 2 — confirmed. R3 arXiv:1005.1694, journal ref DAM 161 (2013) 301–306; §1.1: Wang–Moeller, "within 8 turns and 18 burnt points", Develin–Hartke 2d−2 / 2d−1 confirmed. R4 metadata confirmed.
- Corrections: none needed (Crossref lists R2's first author as "Abdullah Dean", arXiv as "Alexander Dean"; dossier's "A. Dean" is consistent with both).
- Numeric claims spot-checked: 2/3, 8 turns, 2d−2/2d−1, DAM volumes/pages. §6 PR list (#35, #81 open; #171 closed) matches the PR dump.
- Remaining unverified: MacGillivray–Redlin (orientations) result only via R2's citation; brick-wall adjacency in #35 not re-checked.
