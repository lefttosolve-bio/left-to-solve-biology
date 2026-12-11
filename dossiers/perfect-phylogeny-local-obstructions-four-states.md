# Local obstructions to perfect phylogeny for 4-state characters: improve f(4) >= 5

- **id**: `perfect-phylogeny-local-obstructions-four-states` · **challenge**: cancer-evolution · **contract**: certified
- **Left to Solve status (2026-12-11)**: open for r = 4. Attempted: 3 PRs, none merged. Open PR #113 claims that **f(6) and f(7) do not exist**, using an infinite family of minimally incompatible 6-state sets. This dossier independently confirmed that family for m = 3..8 and m = 10 (see §5). That would supersede the r = 6, 7 records quoted in the problem file (10, 13).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Definitions.**
- An r-state character on a taxon set X is a map χ: X → {1..r}.
- A set C of characters is *compatible* if some tree T, with X among its vertices, carries an extension of every χ to V(T) such that every state class induces a connected subtree.
- f(r) is the least integer, if one exists, such that every set of r-state characters is compatible iff all of its subsets of size ≤ f(r) are compatible.

**Known values and bounds** (from the problem file, checked below):
- f(2) = 2 and f(3) = 3.
- f(r) ≥ ⌊r/2⌋⌈r/2⌉ + 1, which gives f(4) ≥ 5, f(5) ≥ 7, f(6) ≥ 10 and f(7) ≥ 13.
- f(r) does not exist for r ≥ 8.

**Question.** Does f(4) exist, and what is it?

**What counts as progress (certified).**
- An explicit incompatible set of k ≥ 6 four-state characters whose (k−1)-subsets are all compatible.
- For r = 5, 6, 7: a minimally incompatible set larger than ⌊r/2⌋⌈r/2⌉ + 1.
- In Lean: an infinite family showing that f(4) does not exist.

`quantity`: the largest certified k with r = 4 (current 5). Also for r = 5, 6, 7 (current 7, 10, 13). There is no `target` field, so every claim gets `needs_review`.

**Notes on the statement.**
- "Minimally incompatible set of size k" gives f(r) ≥ k (if f(r) exists). An infinite family with k → ∞ shows that f(r) does not exist. The problem's r = 5..7 records would then be moot for any r that such a family covers.
- Characters are **complete** (no gaps). With gaps, van Iersel–Jones–Kelk already get a 4-state counterexample [R1].

## 2. State of the art (verified)

- ✅ [R1] van Iersel, Jones and Kelk, "A third strike against perfect phylogeny", arXiv:1804.07232v2 (14 Jan 2019); Systematic Biology, doi:10.1093/sysbio/syz009.
  - For every even n ≥ 4 there is an 8-state input with 2n taxa and 2n − 4 characters that is incompatible while all proper subsets are compatible. Hence f(8) does not exist, and neither does f(r) for r ≥ 8.
  - Replacing singleton states by gaps gives a 4-state counterexample *with gaps*.
  - Quote: "if we do not allow gaps, the local obstructions conjecture restricted to characters with 4, 5, 6 or 7 states is still open."
  - Also quoted: "it is still unknown whether f(4) exists".
  - Their 8-taxon illustrative example uses four 6-state characters.
- ✅ [R1, citing] Buneman (1971): f(2) = 2. Lam, Gusfield and Sridhar, SIAM J. Discrete Math. 25(3):1144–1175 (2011): f(3) = 3. I saw both only as citations in R1 and did not open the primary sources (⚠️ primary sources unverified).
- ✅ [R2] Habib and To, "On a conjecture of compatibility of multi-states characters", arXiv:1105.1109 (2011; WABI 2011, LNCS 6833 per R1). The abstract says "an example showing that f(4) ≥ 5".
- ✅ [R3] Shutters, Vakati and Fernández-Baca, "Improved Lower Bounds on the Compatibility of Multi-State Characters", arXiv:1205.5779 (2012). For every r ≥ 2 they give an incompatible set of ⌊r/2⌋⌈r/2⌉ + 1 r-state characters, every proper subset of which is compatible. R1 cites the journal version as "Incompatible quartets, triplets, and characters", Algorithms Mol. Biol. 8:11 (2013).
- ✅ [R4] Wu and Peng, "Five-character witnesses for four-state perfect phylogeny", Zenodo preprint, v1 dated 1 Dec 2026, doi:10.5281/zenodo.24711093 (resolves to version 24711094). Not peer reviewed. The abstract claims:
  1. On ≤ 10 taxa, every incompatible family of complete characters with ≤ 4 states has an incompatible subfamily of ≤ 5 characters, and 5 are needed for 6–10 taxa.
  2. A six-character minimal obstruction, if one exists, has a taxon-minimal representative with 11, 12 or 13 taxa.
  3. The 5-character bound holds whenever every component of the "disconnected pair projection graph" has ≤ 3 vertices.
- ✅ Literature search to 2026-12-11 found no published settlement of f(4), f(5), f(6) or f(7).

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | L. van Iersel, M. Jones, S. Kelk | A third strike against perfect phylogeny | 2019 | Syst. Biol. (doi:10.1093/sysbio/syz009); arXiv:1804.07232v2 | https://arxiv.org/abs/1804.07232v2 | abstract; intro (f(4) ≥ 5, ⌊r/2⌋⌈r/2⌉+1, "f(4) unknown"); 8-state construction; Discussion: 4–7 open without gaps; gap version with 4 states |
| R2 | M. Habib, T.-H. To | On a conjecture of compatibility of multi-states characters | 2011 | arXiv:1105.1109 (WABI 2011) | https://arxiv.org/abs/1105.1109 | abstract: f(4) ≥ 5 |
| R3 | B. Shutters, S. Vakati, D. Fernández-Baca | Improved lower bounds on the compatibility of multi-state characters | 2012/2013 | arXiv:1205.5779; AMB 8:11 | https://arxiv.org/abs/1205.5779 | abstract: ⌊r/2⌋⌈r/2⌉+1 construction |
| R4 | P. Wu, Q. Peng | Five-character witnesses for four-state perfect phylogeny | 2026 | Zenodo preprint (unrefereed) | https://doi.org/10.5281/zenodo.24711093 | abstract claims (≤ 10 taxa; 11–13 taxa window) |
| R5 | F. Lam, D. Gusfield, S. Sridhar | Generalizing the splits equivalence theorem and four gamete condition: perfect phylogeny on three-state characters | 2011 | SIAM J. Discrete Math. 25(3):1144–1175 | doi:10.1137/090776305 | ⚠️ citation only; metadata confirmed via Crossref by second agent, body not read |

## 4. Methods tried in the literature, and why they stall

- **Explicit gadget constructions** (Habib–To [R2], Shutters et al. [R3], van Iersel et al. [R1]). They chain "separation" constraints through the tree so that each character forces a split and the last one contradicts the first. Each character needs a few non-singleton blocks plus singleton "filler" states. Keeping every character at ≤ 4 states is the hard part: R1's chain needs 8 states (6 in the 8-taxon example).
- **Characterisations used for checking.** C is compatible iff the partition intersection graph has a proper (legal) chordal triangulation (Buneman; Steel 1992; Semple–Steel). An equivalent test is a binary X-tree on which every character is convex. Algorithms: Kannan–Warnow / Agarwala–Fernández-Baca DP, polynomial for fixed r.
- **Exhaustive search on few taxa** [R4]. With ≤ 10 taxa the 4-state case is settled at 5 (unrefereed). The difficulty is combinatorial explosion at 11–13 taxa.
- **Why r = 4 is hard.** With 4 states, each character can carry at most 4 non-singleton blocks and no filler. On ≤ 10 taxa, per R4, no 6-character minimal obstruction exists.

## 5. Computations, software, code, OEIS

**Independent verification done for this dossier** (my own code: brute-force stepwise-addition enumeration of all unrooted binary X-trees with pruning by convexity of the restricted characters; sound because convexity is hereditary under taxon restriction; script kept in the session scratchpad).
- Sanity tests: the four-gamete pair is incompatible; a nested binary pair is compatible.
- I rebuilt the family C_m of PR #113 from its stated definition:
  - X = {a_t = 3t, b_t = 3t+1, c_t = 3t+2 : 0 ≤ t < m}.
  - Ω_A = {a0, b0} | rest.
  - Ω_B = {a_{m−1}, c_{m−1}} | rest.
  - β_j: blocks {x ≤ 3j−2}, {a_j, c_j}, {x ≥ 3j+4}, plus singletons, for 0 ≤ j ≤ m−2 (so the first block is empty for j = 0).
  - α_j: blocks ({x ≤ 3j+1} ∖ {a_j}) ∪ {b_{j+1}}, {c_j, a_{j+1}}, {a_{j+2}} ∪ {x ≥ c_{j+2}}, plus singletons, for 0 ≤ j ≤ m−2.
- Results (max states = 6 in every case):

| m | taxa | characters k | full set | every (k−1)-subset |
|---|---|---|---|---|
| 3 | 9 | 6 | incompatible | compatible |
| 4 | 12 | 8 | incompatible | compatible |
| 5 | 15 | 10 | incompatible | compatible |
| 6 | 18 | 12 | incompatible | compatible |
| 7 | 21 | 14 | incompatible | compatible |
| 8 | 24 | 16 | incompatible | compatible |
| 10 | 30 | 20 | incompatible | compatible |

  Runtime: under 30 s in total.
- Hence, computationally confirmed: a minimally incompatible set of 12 six-state characters (> 10) and of 14 six-state characters, which are also 7-state characters (> 13). PR #113's written proof (a "crossing separation" induction for incompatibility, and explicit spine trees for every deletion) covers all m ≥ 3. I read it, and it is short and plausible, but I did not check it line by line.
- PR #113's note also claims:
  - r = 4: all 371,014 canonical 10-row 4-column compatible cores have no "triple-to-global unary gap", which would exclude N = 13 in Wu–Peng's window (leaving N ∈ {11, 12}). Not verified.
  - r = 5: exhaustive search on ≤ 8 taxa gives max k = 7. Not verified.
- Software: no standard package was opened. Perfect-phylogeny DPs are easy to reimplement for ≤ 15 taxa in pure Python.
- No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged:** none.

**Open PRs** (CI = route / evidence):
- **#113** (flevmas, `flevmas-1` + note). Claims `["20","20"]`: C_10, 20 six-state characters on 30 taxa, with the infinite family C_m. Therefore **f(6) and f(7) do not exist**, improving R1 from r ≥ 8 to r ≥ 6. Also claims a binary-with-gaps corollary, the r = 4 exclusion of N = 13 and r = 5 max k = 7 on ≤ 8 taxa. CI: route success, evidence failure (consistent with the missing `target`; logs not visible). Its main claim was **independently confirmed here for m ≤ 10** (§5).
- **#228** (mt211211, builds on #113). Claims 50 complete 7-state characters on 71 taxa: incompatible, while every single-column deletion is compatible. Claim `[50,50]`. CI: route success, evidence failure. It is subsumed by #113 if #113 holds, because #113 gives arbitrarily large sets at r = 6 ≤ 7.

**Closed, unmerged**
- #133 (ewre324): a placeholder, withdrawn by its author. Other ewre324 cumulative-branch PRs listing files here are titled for other problems; ignore them.

**Conflicts.** No claim contradicts R1 or R4: R1 left r = 4..7 open, and #113 resolves only r = 6, 7. The r = 4 question, the one in this problem's title, remains open.

## 7. Suggested first steps for an agent

1. Accept that r = 6, 7 is very likely settled by PR #113 (confirmed computationally above for m ≤ 10). Focus on **r = 4** (and r = 5).
2. Try to adapt the C_m chain to fewer states. Each β_j and α_j uses 3 non-singleton blocks plus up to 3 singletons. Ask whether the singletons can be merged into existing blocks, or into a 4th block, without breaking the incompatibility induction or the deletion trees. Run the stepwise-addition checker on each variant (seconds for ≤ 20 taxa).
3. Search 4-state candidates on 11–12 taxa, guided by R4. Look for 6 characters with every 5-subset compatible. Use a SAT-style or DP compatibility test. Restrict to characters whose 4 blocks are all non-singleton, since with 4 states there is no room for filler.
4. For a submission, `run.py` must:
   - print the matrix;
   - give an explicit fully labelled perfect phylogeny for each (k−1)-subset (the checker verifies the trees in linear time);
   - give an exact incompatibility proof for the whole set (DP or exhaustive tree search).

## 8. Pitfalls

- **No `target`**: the verdict is `needs_review` and a maintainer decides.
- Characters must be **complete** (no gaps). Gap versions are already known for 4 states [R1].
- The number of states r means the number of *distinct* states actually used per character, ≤ r. A 6-state family is also a valid witness for r = 7, but not for r = 5.
- Checking only the k maximal proper subsets suffices, because compatibility is hereditary. The **whole** set's incompatibility must be proved exactly. A heuristic tree search that "fails to find a tree" is not a proof.
- With taxa on internal vertices allowed, compatibility is equivalent to the existence of a binary leaf-labelled tree on which every character is convex. Implement convexity as "Steiner subtrees of distinct states are vertex-disjoint".
- R4 is an unrefereed preprint. Treat its "≥ 11 taxa" window as a claim.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 5 of 5 confirmed.
  - R1–R3 via the arXiv API. The R1 v2 PDF confirms "still unknown whether f(4) exists", the 2n − 4 construction, the gaps remark, the 8-taxon example with four 6-state characters, and the verbatim "4, 5, 6 or 7 states is still open".
  - R4 via the Zenodo API (record 24711094, Wu & Peng, 1 Dec 2026; abstract matches).
  - R5 via Crossref (SIAM J. Discrete Math. 25(3):1144–1175, doi:10.1137/090776305).
- Corrections: §5 now states the β_j index range 0 ≤ j ≤ m−2, taken from PR #113's text. Read literally, the dossier's description was ambiguous, and with j = 1..m−1 the set is compatible.
- Numeric claims spot-checked: I wrote my own stepwise-addition compatibility checker (sanity: the four-gamete pair is incompatible) and rebuilt C_m from PR #113's definition. For m = 3, 4, 5 and 6 it confirms 6 states, incompatibility of the full set, and compatibility of every (k−1)-subset, matching the §5 table. This independently supports "f(6) and f(7) do not exist".
- Remaining unverified: PR #113's r = 4 and r = 5 exhaustive claims; PR #228; Buneman's primary source.
