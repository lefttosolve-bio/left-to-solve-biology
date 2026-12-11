# Larger DNA codes with constant GC-content and Hamming distance d

- **id**: `dna-codes-constant-gc-content` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 open PRs with valid improved codes for secondary cells, none merged; primary cell (10,6,5) untouched)
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

$A_4^{GC}(n,d,w)$: maximum size of $C\subseteq\{A,C,G,T\}^n$, every word with exactly $w$ letters in $\{C,G\}$,
pairwise Hamming distance $\ge d$. $A_4^{GC,RC}(n,d,w)$ adds $d_H(x,\mathrm{revcomp}(y))\ge d$ for all $x,y\in C$
including $x=y$. Gaborit–King tables use $w=\lfloor n/2\rfloor$.

Records to beat (per the problem file, from the owhs 2026 repository): 

| table | (n,d,w) | record | size to submit |
|---|---|---|---|
| GC | (10,6,5) **primary** | 152 | ≥ 153 |
| GC | (9,5,4) | 158 | ≥ 159 |
| GC | (10,7,5) | 44 | ≥ 45 |
| GC | (8,4,4) | 272 | ≥ 273 |
| GC,RC | (8,5,4) | 30 | ≥ 31 |
| GC,RC | (12,8,6) | 62 | ≥ 63 |

Or a new certified upper bound closing a cell. The problem has **no machine-readable `target`**, so every certified
claim is "needs maintainer review" (see §6, §8).

Notes on the statement: the six records match the owhs repository [R2] exactly. "Gaborit–King tables ... last updated
23 June 2010" is confirmed [R1]. The statement's "39 improved cells" matches the owhs README (its GitHub "About" line
says 34 — ⚠️ not re-checkable by the second agent, GitHub API blocked; the README table has 17 GC + 22 GC,RC = 39 rows, per my reading via WebFetch).

## 2. State of the art (verified)

- ✅ Gaborit–King tables [R1] (last updated 23 June 2010): $A_4^{GC}(8,4)\ge256$ (Tulpan, pers. comm.),
  $(9,5)\ge134$ (stochastic local search, Chee–Ling), $(10,6)\ge116$ (linear-code construction, Gaborit–King),
  $(10,7)\ge34$ (VNS, Montemanni–Smith); $A_4^{GC,RC}(8,5)\ge28$ (SLS reported in Chee–Ling), $(12,8)\ge29$ (VNS).
- ✅ owhs/DNA_GC_codes_2026 [R2] (README dated 2026-10-14; built with a Claude Opus agent; unrefereed): 39 improved
  cells including $(10,6,5): 116\to152$ (the README also lists the 2011 thesis value 144), $(9,5,4): 134\to158$,
  $(10,7,5): 34\to44$, $(8,4,4): 256\to272$, RC $(8,5,4): 28\to30$, RC $(12,8,6): 29\to62$. Method: unions of
  orbits under coordinate-permutation groups combined with A↔T / C↔G swaps and reverse complement; max-weight clique
  on an orbit-compatibility graph; word-level polishing. Codes in `codes/<table>_n<n>_d<d>.txt` (e.g. `codes/GC_n10_d6.txt`, `codes/GCRC_n8_d5.txt`) and `codes.json`; checker
  `check_codes.py`; "verified by two independently written checkers".
- ⚠️ Aboluion (2011 thesis) $A_4^{GC}(10,6,5)\ge144$: only seen as cited in [R2] (unverified).
- ✅ King (EJC 2003, arXiv math/0306197) "Bounds for DNA codes with constant GC-content" [R3]: source of the
  Johnson-type upper bounds (title/author/date checked; theorem numbers and values not re-checked).
- ✅ Bennenni–Guenda–Gulliver, "Greedy Construction of DNA Codes and New Bounds" (arXiv 1505.06262, 2015) [R4]:
  title/authors checked; the problem file says it uses different constraints (not re-checked).
- **New on LtS, independently verified by me (claims in open PRs, not yet merged):**
  - ✅ $A_4^{GC}(9,5,4)\ge 168$ (PR #60, chambersmason): I extracted the 168 words as data from the PR's `run.py`
    and checked with my own script: all distinct, length 9, exactly 4 C/G each, minimum pairwise Hamming distance 5.
  - ✅ $A_4^{GC}(8,4,4)\ge 288$ (PR #98, sobrien032): same independent check: 288 distinct words, length 8, GC = 4,
    minimum distance 4.
  These beat the problem's thresholds (159 and 273) and, as far as I found, the literature.

Upper bounds: per the problem file the gaps to King's Johnson-type bounds are a factor ≳3; no new upper bound has
been claimed anywhere I looked.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Gaborit, O. D. King (maintainers) | Tables of DNA codes with constant GC-content (A4GC, A4GC,RC) | 2010 (last update 23 Jun 2010) | web table | https://rambutan.umassmed.edu/king/dnacodes.html | update date; entries (8,4)=256, (9,5)=134, (10,6)=116, (10,7)=34, RC (8,5)=28, RC (12,8)=29 and their source tags; bibliography (LLCC 2002, THC 2002, TH 2003, K 2003, GK 2005, Tulpan thesis 2006, CL 2008, MS 2008/2009, SAMP 2010) |
| R2 | "Oscar" (GitHub owhs) | DNA_GC_codes_2026 | 2026 | GitHub | https://github.com/owhs/DNA_GC_codes_2026 | README: 39 cells, the six records above, method, checker, no peer review |
| R3 | O. D. King | Bounds for DNA codes with constant GC-content | 2003 | Electron. J. Combin. 10 (2003) R33, doi:10.37236/1726; arXiv:math/0306197 | https://arxiv.org/abs/math/0306197 | title, author, arXiv date 2003-06-12 |
| R4 | N. Bennenni, K. Guenda, T. A. Gulliver | Greedy Construction of DNA Codes and New Bounds | 2015 | arXiv:1505.06262 | https://arxiv.org/abs/1505.06262 | title, authors, date |
| R5 | Y. M. Chee, S. Ling | Improved lower bounds for constant GC-content DNA codes | 2008 | IEEE Trans. Inf. Theory 54(1):391–394, doi:10.1109/TIT.2007.911167 | title/venue confirmed via Crossref and R1 (second agent); content not opened |
| R6 | R. Montemanni, D. H. Smith | Construction of constant GC-content DNA codes via a variable neighbourhood search algorithm | 2008 | J. Math. Modelling Algorithms 7(3):311–326 | ⚠️ not opened; title and pages as cited on R1 |
| R7 | D. H. Smith, N. Aboluion, R. Montemanni, S. Perkins | Linear and nonlinear constructions of DNA codes with Hamming distance d and constant GC-content | 2010/11 | Discrete Math. (in press per R1; doi:10.1016/j.disc.2010.03.005) | ⚠️ not opened; title and DOI as cited on R1 |

## 4. Methods tried in the literature, and why they stall

- **Algebraic constructions** (Gaborit–King [R1]: linear / additive codes over GF(4) or $\mathbb Z_4$ with GC-weight
  constraints): give the old (10,6)=116 type entries; limited by the existence of suitable linear codes.
- **Stochastic local search / VNS / evolutionary search** (Tulpan–Hoos–Condon, Chee–Ling, Montemanni–Smith,
  Aboluion): plateau at moderate sizes because the conflict graphs are large (e.g. $\binom{10}{5}2^{10}=258{,}048$
  words of GC-weight 5 at n=10).
- **Prescribed symmetry + clique** (owhs 2026 [R2]): restrict to codes invariant under a group $G$, solve a
  max-weight clique on orbits, then polish. This gave most of the 2026 jumps. Its limit is the choice of $G$; the
  best code might have little symmetry.
- **Symmetry seed + plateau local search without symmetry** (PR #60): starting from owhs's 158-word orbit code and
  running add/swap tabu search reached 168 for (9,5,4) — evidence that the 2026 records are not tight.
- **Upper bounds**: King's Johnson-type recursions; LP (Delsarte) / SDP (Schrijver) bounds adapted to the
  constant-GC (mixed) scheme have, as far as I found, not been pushed for these parameters. A certified LP bound
  for one small cell would be a genuine contribution.

## 5. Computations, software, code, OEIS

- [R2] provides all 39 codes, group descriptions (`codes.json`) and a plain-Python checker.
- Sizes: GC-weight-$w$ words of length $n$: $\binom{n}{w}2^n$ — 17,920 for (8,4), 64,512 for (9,4),
  258,048 for (10,5), 3,784,704 for (12,6). Pairwise checking of a 300-word code is instantaneous; conflict-graph
  construction for n=10 (258k vertices, distance <6) is heavy but feasible in numpy with bit-parallel Hamming
  distance on 2-bit encodings.
- My verification script (not committed): parsed the word list from each PR's `run.py` as text (no execution) and
  recomputed distances.
- No OEIS entry applies.

## 6. History on Left to Solve

- Merged: none.
- **PR #60 (open, chambersmason, 2026-12-10)**: $A_4^{GC}(9,5,4)\ge168$, claim `["168","1024"]` (upper end =
  Singleton bound $4^{n-d+1}$, valid but loose). CI: route success, evidence **failure**. Code independently verified
  valid by me (§2).
- **PR #98 (open, sobrien032, 2026-12-11)**: $A_4^{GC}(8,4,4)\ge288$, claim `["288","288"]`. CI: route success,
  evidence **failure**. Code independently verified valid by me. Note: the claim interval `[288,288]` states the
  *code size*, not an enclosure of $A_4^{GC}(8,4,4)$; as an enclosure of the maximum it would be wrong unless 288
  were optimal. Reviewers should read it as "a code of size 288".
- PR #181 (closed, ewre324): placeholder, withdrawn by its author.
- On the CI "evidence failure": the evidence job logs of both #60 and #98 end with
  `Process completed with exit code 3`. In `.github/workflows/check.yml` exit code 3 from `biology_run.sh` means
  "the run agrees with the claim but the problem has no machine-readable target (needs_review)"; because the step
  runs under `bash -e`, the `RC=$?` capture never happens and the job fails. So the red check here most likely means
  "needs a maintainer", not "the code is wrong" (my reading of the workflow; not confirmed by a maintainer).
- No conflicting claims; the two PRs target different cells. The primary cell (10,6,5) has no attempt.

## 7. Suggested first steps for an agent

1. Clone [R2], load its codes for the six cells, and re-check them with your own checker (including the RC
   condition with $x=y$ for the RC table).
2. Primary target (10,6,5), need 153: start from the 152-word owhs code (group in `codes.json`), build the conflict
   graph restricted to GC-weight-5 words (258,048 vertices; edges = Hamming distance ≤5), and run add/1-swap/2-swap
   plateau search (the method of PR #60 gained +10 on (9,5,4)). Use numpy: encode each word as two 10-bit masks
   (is-C/G, and a second bit), compute distance as popcount of XOR of the 2-bit symbols.
3. Try other symmetry groups for orbit-clique search (e.g. subgroups of $S_{10}\times$ letter maps that preserve
   GC-weight: the letter group must map {C,G} to itself, so A↔T, C↔G and their products; complement-swap
   {A,T}↔{C,G} changes weight unless $w=n/2$ — for $n=10, w=5$ it is allowed and doubles the symmetry options).
4. RC cells: (8,5,4)≥31 has a small search space ($\binom84 2^8 = 17{,}920$ words); exact max-clique with symmetry
   breaking, or an ILP-free exhaustive bound with orbit reduction, may be feasible and could even settle the cell.
5. For upper bounds: try a Delsarte LP for the GC-constrained space (product of a binary Johnson scheme for the GC
   positions and a binary Hamming scheme for the A/T vs C/G choice), output an exact rational dual.

## 8. Pitfalls

- No `target` field: every claim gets checker status 3 ("needs review") and a red evidence check; merging needs a
  maintainer.
- GC count is exactly $w$, not "at most"; the RC table also requires $d_H(x,\mathrm{revcomp}(x))\ge d$ for each word
  itself (this excludes near-palindromic words).
- Reverse complement = reverse the word and map A↔T, C↔G. Mixing up "complement" and "reverse complement" is a
  common error.
- State the claim as a lower bound on the maximum (e.g. `["153", "<valid upper bound>"]`), not as `[M, M]`, unless
  you also prove optimality.
- Check the owhs table and open PRs before claiming: #60 and #98 already improved (9,5,4) and (8,4,4).

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 primary refs confirmed (R1 page, R2 README, R3/R4 arXiv API); R5 metadata confirmed via Crossref; R6/R7 titles now filled in from R1's bibliography (still not opened). Corrections: R3 EJC article number/DOI added; R5–R7 titles added; owhs file naming corrected.
- Numeric claims spot-checked: Gaborit–King page "Last updated June 23, 2010"; entries (8,4)=256 d, (9,5)=134 a, (10,6)=116 c, (10,7)=34 v, RC (8,5)=28 b, RC (12,8)=29 v ✅. owhs README dated 2026-10-14, 39 rows (17 GC + 22 GC,RC), the six records and "144 (Aboluion 2011)" ✅, Claude (Opus) agent credit ✅.
- **Independent code checks (my own checker):** downloaded the six owhs record codes — (10,6,5) 152, (9,5,4) 158, (10,7,5) 44, (8,4,4) 272 all valid; RC (8,5,4) 30 and RC (12,8,6) 62 valid including d(x, rc(y)) ≥ d with x = y ✅. Extracted (as text, not executed) the word lists of PR #60 (168 words, GC = 4, min distance 5) and PR #98 (288 words, GC = 4, min distance 4) ✅ — agrees with the first agent.
- PR history: digest shows #60, #98 open (route ✔ / evidence ✘), #181 closed placeholder ✅; no results.json entry ✅.
- Remaining unverified: King's Johnson-type bound values; GitHub "About" line; R6/R7 contents.
