# Quaternary edit-distance codes (DNA barcodes) of length 6–7

- **id**: `dna-edit-distance-codes-short` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (3 open PRs, none merged): two independent valid 365-word codes for $E_4(7,3)$; one note claiming $E_4(6,4)=30$ (computer proof, unverified)
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

$E_4(n,d)$ = maximum size of $C\subseteq\{A,C,G,T\}^n$ with pairwise Levenshtein (unit-cost insertion, deletion,
substitution) distance $\ge d$. $d=3$ = single-edit-correcting codes.

Bounds per the problem file (maintained table of 5 Dec 2026): $30\le E_4(6,4)\le32$, $20\le E_4(7,5)\le24$,
$120\le E_4(6,3)\le176$, $364\le E_4(7,3)\le614$.

Primary question: determine $E_4(6,4)$ — a 31-word code, or a certified proof of $E_4(6,4)\le31$ (or $=30$).
Secondary: $E_4(7,5)\ge21$; $E_4(6,3)\ge121$; $E_4(7,3)\ge365$; any improved upper bound. The problem has **no
machine-readable `target`**, so every certified claim is "needs maintainer review".

Notes: all four bound pairs match the maintained table [R1] as of its 2026-12-05 update. The `why_open` attribution
"Houghten–Ashlock–Lenarz 2006; Baker–Flack–Houghten 2008" was not checked; Houghten's own table [R3] attributes the
lower bounds 114 and 356 to Ashlock, Houghten, Brown & Orth, *BioSystems* 110 (2012).

## 2. State of the art (verified)

- ✅ Houghten's quaternary edit-metric table [R3] (last updated 13 Nov 2023): $E_4(6,3)$ 114–176 (upper: Houghten
  Aug 2005, "E4(5,3) = 44 and thus E4(6,3) ≤ 176"); $E_4(6,4)$ 28–32 (upper: Ashlock & Houghten, July 2005);
  $E_4(7,3)$ 356–614; $E_4(7,5)$ 18–24 (upper: Houghten, Aug 2006).
- ✅ Yeung, "Coding Agents for Coding Theory", arXiv 2609.39081 (30 Sep 2026; accepted at the 6th MATH-AI workshop,
  NeurIPS 2026) [R2]: prescribed-symmetry search with an LLM coding agent; abstract states $E_4(6,3)\ge120$ (from 114)
  and twelve further lower bounds for lengths 6–9, distances 3–6.
- ✅ Yeung's maintained table [R1] (updated 2026-12-05): $E_4(6,3)$ 120–176 (Klein four-group symmetry + local
  search), $E_4(6,4)$ 30–32, $E_4(7,3)$ 364–614 ($C_3\times C_2$ symmetry), $E_4(7,5)$ 20–24; many other quaternary
  cells changed Sept–Dec 2026 (contributors include Kurtzemann and Stone).
- ✅ Yeung's 30-word code for (6,4) (file `edit4_n6_d4_size30.txt` on [R1], invariant under a group of order 2,
  "DIAGONAL ... +rev"): I recomputed all 435 distances: minimum 4 (312 pairs at 4, 78 at 5, 45 at 6).
- ✅ Weindel–Heckel, "LLM-Guided Search for Deletion-Correcting Codes", arXiv 2504.00613 (v1 1 Apr 2025, later
  version online 5 Jun 2026) [R4]: Table 3 (quaternary single-edit-correcting codes) gives for $n=6$ LP upper bound
  215, ILP upper bound 212, best heuristic 113 (ReduMIS); for $n=7$: 744 / 853 / 352. These are weaker than
  176/614 and 120/364.
- **New on LtS, independently verified by me (open PRs):**
  - ✅ $E_4(7,3)\ge365$ — PR #58 (theopavlove) and PR #61 (chambersmason), two codes sharing 362 of 365 words (both
    grown from Yeung's 364-word code). I extracted both word lists from the PRs' `run.py` as text and recomputed all
    66,430 Levenshtein distances with my own DP: both valid (minimum distance 3).
  - ⚠️ $E_4(6,4)\le30$, hence $E_4(6,4)=30$ — claimed in PR #237 (evnsnclr), a 2,133-line note with C++ sources;
    not independently verified (see §6).

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | A. Yeung (maintainer) | Edit-metric code bounds (table) | 2026 (updated 2026-12-05) | web | https://abrahamyeung.com/edit-codes | the four cells, sources, update dates of other cells; downloaded the 30-word (6,4) code and re-checked it |
| R2 | A. Yeung | Coding Agents for Coding Theory | 2026 | arXiv:2609.39081 (MATH-AI @ NeurIPS 2026) | https://arxiv.org/abs/2609.39081 | abstract: E4(6,3) ≥ 120, twelve further bounds, failure modes of the agent |
| R3 | S. Houghten | Quaternary edit-metric code bounds | 2023 (updated 13 Nov 2023) | web | https://cosc.brocku.ca/~shoughten/quaternaryedit.html | the four cells and their sources |
| R4 | F. Weindel, R. Heckel | LLM-Guided Search for Deletion-Correcting Codes | 2025/2026 | arXiv:2504.00613 | https://arxiv.org/abs/2504.00613 | metadata; Table 3 values for n = 6, 7 |
| R5 | D. Ashlock, S. K. Houghten, J. A. Brown, J. Orth | On the synthesis of DNA error correcting codes | 2012 | BioSystems 110 (2012) 1–8 | ⚠️ not opened; title/pages as cited on R3, which attributes E4(6,3) ≥ 114 and E4(7,3) ≥ 356 to it |
| R6 | A. Yeung | coding-agents-coding-theory (code repository) | 2026 | GitHub `Abraham-y/coding-agents-coding-theory` | ⚠️ not opened (PR #61 says it holds `best/edit4_n7_C3xC2_size364.txt`) |

## 4. Methods tried in the literature, and why they stall

- **Lexicodes, evolutionary algorithms, conflict-graph heuristics** (Houghten, Ashlock et al.; [R3],[R5]): built the
  pre-2026 table; stall at local optima of max independent set in the conflict graph (4,096 vertices for n=6,
  16,384 for n=7).
- **Prescribed symmetry + local search** (Yeung [R2]): restrict to codes invariant under a small group (letter
  permutations combined with reversal), search on orbits. Gave +6 for (6,3), +2 for (6,4), +2 for (7,5), +8 for (7,3).
- **Unrestricted plateau search from the symmetric seed** (PRs #58, #61): gave 365 for (7,3); both independent
  efforts got exactly +1, suggesting 365 is a local plateau.
- **MIS solvers / LLM-guided program search** (Weindel–Heckel [R4]): good for deletion codes, below record for
  edit codes at n = 6, 7.
- **Upper bounds**: the 176 for (6,3) comes from $E_4(6,3)\le 4E_4(5,3)$ with $E_4(5,3)=44$ (first-letter
  partition); LP (215) is weaker. For (6,4) the upper bound 32 dates from 2005. Exhaustive clique search with
  symmetry breaking is the natural route; PR #237 claims to have done it for (6,4).

## 5. Computations, software, code, OEIS

- Codes: [R1] serves files such as `https://abrahamyeung.com/edit-codes/codes/edit4_n6_d4_size30.txt` (with SHA-256
  of the codewords). [R6] reportedly holds the 364-word (7,3) code.
- Useful fact (stated in PR #237 and easy to re-derive): for equal-length words, $\mathrm{lev}(x,y)\ge4$ iff
  $d_H(x,y)\ge4$ and every pair of single deletions $x^{(i)},y^{(j)}$ has $d_H\ge2$. Analogous characterisations
  speed up conflict-graph construction for other $d$.
- Graph sizes: n=6: 4,096 vertices; n=7: 16,384. All-pairs Levenshtein for n=7 is $1.3\cdot10^8$ pairs: do it with
  the deletion characterisation in numpy, not with a Python DP.
- No OEIS entry checked.

## 6. History on Left to Solve

- Merged: none.
- **PR #58 (open, theopavlove, 2026-12-10)**: $E_4(7,3)\ge365$, claim `["365","744"]` (744 = Hamming sphere-packing
  bound $4^7/22$, valid since Levenshtein ≥ 3 implies Hamming ≥ 3). CI: route success, evidence failure (exit code 3
  in the log). Code verified valid by me.
- **PR #61 (open, chambersmason, 2026-12-10)**: same cell, 365 words, claim `["365","1024"]` (Singleton bound). CI:
  route success, evidence failure (exit code 3). Code verified valid by me. **Duplicate effort with #58** (362/365
  words in common); both were opened on 2026-12-10, #58 has the lower PR number.
- **PR #237 (open, evnsnclr, 2026-12-11)**: note only (`notes/dna-edit-distance-codes-short/evnsnclr-1.md`), claims
  $E_4(6,4)\le30$ and hence $E_4(6,4)=30$, by a computer proof: (i) in a 31-word code each symbol occurs at most 8
  times in the first and in the last position (enumeration of 58,427 canonical 9-cliques of 5-letter suffixes,
  then 138,913 + 67,826 17-word starts, none completing); (ii) a case analysis on the 4×4 first/last-letter matrix
  with exhaustive clique searches ("3,545,414,528 compatible joins"). Ten C++/Python source files are embedded; the
  authors report 317.7 s on Linux with 8 threads (GCC 14.2), 677–980 s on macOS. No CI checks (note-only PR, no
  evidence directory). **Not independently verified.** If correct it settles the primary question; it needs a
  human review of the case split and an independent re-run, ideally a second implementation.
- No other PRs (the ewre324 batch did not include this problem).

## 7. Suggested first steps for an agent

1. Download the current codes from [R1] and re-check them; re-check that the table still says 30–32, 20–24,
   120–176, 364–614 (it is being updated by several contributors).
2. **Review PR #237** rather than duplicating it: re-implement step (i) (first-letter balance lemma) independently in
   Python+numpy. The 9-clique enumeration over 5-letter suffixes (1,024 vertices, distance ≥4 graph) is small
   enough for the sandbox; this is a concrete, checkable piece of the claimed proof.
3. For (7,5) ≥ 21: 16,384 vertices, sparse compatibility (distance ≥5 is strong): exact max-clique with symmetry
   breaking on the first letter, or orbit-clique search under letter-permutation × reversal groups, may be feasible.
4. For (6,3) ≥ 121: start from Yeung's 120 (Klein-four symmetric); try unrestricted plateau / tabu search as PRs
   #58/#61 did for (7,3).
5. For upper bounds: the first-letter partition always gives $E_4(n,d)\le 4E_4(n-1,d)$, because
   $\mathrm{lev}(ax,ay)=\mathrm{lev}(x,y)$; mixing first- and last-letter partitions (as in #237) is a stronger
   template; an LP with clique constraints (exact rational dual) is another.

## 8. Pitfalls

- No `target` field: the evidence check exits with code 3 ("needs review") and shows as failed; merging needs a
  maintainer.
- Levenshtein distance between equal-length words is not Hamming distance: an insertion+deletion pair can be cheaper
  than two substitutions (e.g. a cyclic shift). Use an exact DP or the deletion characterisation.
- Unit costs only; no transpositions (that would be Damerau distance).
- A claim interval must bracket the true maximum; `[M, M]` is only right if optimality is proved. Upper endpoints
  like 744 (Hamming bound) or 1024 (Singleton) are valid but loose; quoting 614 would need its proof.
- Check open PRs first: (7,3)=365 is already claimed twice; (6,4) upper bound is claimed in #237.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 5 of 6 confirmed (R1 page, R2 arXiv PDF, R3 page, R4 arXiv PDF; R5 title/pages from R3's text); R6 (GitHub) not reachable from this session. Correction: R5's title filled in.
- Numeric claims spot-checked: Houghten table "last modified 13th November, 2023", cells 114–176, 28–32, 356–614, 18–24 ✅; E4(6,4) ≤ 32 (Ashlock & Houghten, July 2005), E4(5,3) = 44 ⇒ E4(6,3) ≤ 176 (Houghten, Aug 2005), E4(7,5) ≤ 24 (Houghten, Aug 2006) ✅. Yeung table "Last updated 2026-12-05", cells 120–176 (Klein four-group), 30–32, 364–614 (C3 × C2), 20–24 ✅; Yeung abstract E4(6,3) ≥ 120 and twelve further bounds; NeurIPS 2026 MATH-AI workshop ✅. Weindel–Heckel Table 3: LP 215/744, ILP 212/853, ReduMIS 113/352 for n = 6/7 ✅.
- **Independent code checks:** downloaded Yeung's 30-word (6,4) code: 435 pairs, Levenshtein distances 4 ×312, 5 ×78, 6 ×45 ✅ (same as first agent). Extracted (as text, not executed) PR #58 and PR #61 word lists: 365 words each, min Levenshtein distance 3, 362 words in common ✅.
- PR history: digest shows #58, #61, #237 open ✅; no results.json entry ✅. The counts in PR #237 ("3,545,414,528 compatible joins", 317.7 s) match its PR body ✅; 58,427 / 138,913 / 67,826 are not in the PR body digest and were not re-checked.
- Remaining unverified: PR #237's upper-bound proof.
