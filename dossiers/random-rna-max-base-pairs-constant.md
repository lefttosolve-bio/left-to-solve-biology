# Expected maximum number of base pairs of random RNA (Nussinov constant)

- **id**: `random-rna-max-base-pairs-constant` · **challenge**: protein-rna-folding · **contract**: certified
- **Left to Solve status (2026-12-11)**: record improved on LtS. Three merged results: PR #18 (U = 0.4334), PR #64 (U = 0.4231) and PR #139 (L = 0.33575, U = 0.4231). The current merged enclosure is **0.33575 ≤ β ≤ 0.4231** (width 0.0873, which meets the U − L < 0.1 milestone). Four further open PRs claim tighter enclosures.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The setting, per the problem file:
- Letters are uniform i.i.d. on {A,C,G,U}.
- Allowed pairs are {A,U}, {G,C}, {G,U}, giving 6 of the 16 ordered letter pairs, so a pair is compatible with
  probability 3/8.
- The minimum hairpin is 3 (j − i − 1 ≥ 3). Structures are non-crossing.
- N(x) is the maximum number of pairs of x.
- N is superadditive under concatenation, so β = lim E[N(X_n)]/n = sup_n E[N(X_n)]/n (Fekete). The limit was proved
  to exist by Clote–Kranakis–Krizanc–Stacho [R1].

Known values per the problem file:
- β ≥ E[N(X₁₁)]/11 = 10143452/(11·4¹¹) ≈ 0.21985. This is the curators' exact enumeration, not a literature value.
  My own Monte Carlo at n = 11 (2000 samples) gives 0.2198 ± 0.0013, consistent with it.
- Monte Carlo estimate β ≈ 0.39 (≈ 0.387 at n = 1000, curators' computation). My own Nussinov DP gives 0.377 ± 0.004
  at n = 200 (10 samples); finite-size values increase with n, so this is consistent.

Machine target (`problems/…json`): known = ["10143452/46137344", "1/2"]; beat lower > 0.30 or upper < 0.49.
- The target has **not** been updated after the merges.
- A new claim such as [0.31, 1/2] would therefore still pass the machine target although it does not improve the
  merged record. Human review must catch this (see §8).

Statement notes:
- The terminology "Nussinov constant" is the curators' own. Clote et al. speak of the "asymptotic expected number of
  base pairs … Nussinov–Jacobson energy model". Their "threshold θ" is the minimum hairpin size [R1].
- The statement is otherwise accurate.

## 2. State of the art (verified)

- ✅ **Existence of the limit** for any compositional frequency, via superadditivity and Fekete's lemma (Theorem 9) [R1].
  - Rigorous bounds or exact values are given only for a **binary** alphabet (pairs between distinct symbols), with
    thresholds. The authors relate this to the "dual" of the Chvátal–Sankoff constant.
  - The paper explicitly says that provable exact values for general compositional frequencies "seem currently to be
    an intractable problem" [R1].
- ✅ Clote et al. simulations [R1]:
  - Table 2: Nussinov–Jacobson with GU, threshold 3, 506 precursor miRNAs, 100 random RNAs of the same size per
    miRNA. Mean ratio 0.3656 (Markov0) vs 0.3966 for real precursor miRNAs.
  - They also state Conjecture 5: under conditions on the mononucleotide frequencies, the uniform composition
    minimises the limit (not proved). Note (second agent): the paper says that for this conjecture "for simplicity,
    we have disallowed GU wobble pairs", so it is stated for Watson–Crick pairs only, not for the AU/GC/GU model here.
- ✅ Related but **different** constants: the expected number of base pairs over all *saturated* secondary structures
  (homopolymer model, no sequence) is 0.337361·n, and for quasi-random saturated structures 0.340633·n (Clote,
  Kranakis, Krizanc, Salvy 2009) [R2]. These are not β.
- ✅ No rigorous numeric bound for the uniform 4-letter case was found in the literature I opened. The only rigorous
  bounds are those produced on Left to Solve (below). ⚠️ An extended web search for analogous results (non-crossing
  matchings of random words, LCS-type constants) turned up only two-sequence (LCS / bipartite) analogues.
- **LtS merged (claimed in the merged PRs; I read the READMEs and re-checked parts, see §6):**
  - β ≤ 2167/5000 = 0.4334 (PR #18).
  - β ≤ 4231/10000 = 0.4231 (PR #64).
  - β ≥ 1343/4000 = 0.33575 (PR #139).
- **LtS open, claimed in PRs (not independently verified):**
  - #197: [3387/10000, 51/125] = [0.3387, 0.408].
  - #236: [139/400, 261/625] = [0.3475, 0.4176].
  - #215: [1723/5000, 1466/3593] ≈ [0.3446, 0.408].
  - #196: [0.327451, 0.4248].
  - Combined best claimed (unmerged): [0.3475, 0.408].

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Clote, E. Kranakis, D. Krizanc, L. Stacho | Asymptotic expected number of base pairs in optimal secondary structure for random RNA using the Nussinov–Jacobson energy model | 2007 | Discrete Appl. Math. 155(6–7):759–787, doi:10.1016/j.dam.2005.04.022 | https://www.sfu.ca/~lstacho/Ladislav_Stachos_site/Publications_files/longestRNA07.pdf | Thm 9 (limit exists), binary-alphabet bounds, "intractable" quote, Table 2 values, Conjecture 5; bib data from bioinformatics.bc.edu/clotelab/BibTeX/DAM |
| R2 | P. Clote, E. Kranakis, D. Krizanc, B. Salvy | Asymptotics of canonical and saturated RNA secondary structures | 2009 | J. Bioinform. Comput. Biol., doi:10.1142/S0219720009004333 | https://arxiv.org/abs/0908.4003 | constants 0.337361, 0.340633 (saturated structures, not sequence-dependent max) |

Background methods that the LtS certificates adapt: the Lueker and Kiwi–Soto LCS bounds and Dančík–Paterson
upper bounds. These are named in the problem file's verify_note; I did not open them (⚠️ unverified).

## 4. Methods tried in the literature, and why they stall

- Literature: only existence of the limit plus simulations for the 4-letter case [R1]. The binary-alphabet analysis
  in [R1] uses LCS-type arguments that do not transfer directly.
- **Lower bounds (LtS)** are **strategy / Bellman certificates**.
  - Fix a finite-memory online pairing policy, then certify in integer arithmetic that T(V) ≥ V + d on all states.
    This gives E[N] ≥ dn − O(1).
  - The family of strategies grows exponentially in window size, stack depth and offset range. That growth limits
    progress: 43M–180M states already approach the 2 GB / 10 min sandbox.
  - Two families have been used: stack strategies (#2, #85; about 0.300 → 0.313) and two-ended "zipper" alignments
    (#139; 0.33575). The zipper family alone has a Monte Carlo ceiling of about 0.357 (#139 README), so it cannot
    reach 0.39.
- **Upper bounds (LtS)** are **first-moment / generating-function certificates**:
  u^{E N} ≤ E u^N ≤ Σ_M u^{|M|} P(x compatible with M).
  - Restricting the sum to one canonical maximum structure per string (saturated and "not widenable") encoded by a
    loop automaton improved 0.4334 → 0.4231.
  - The first moment is inherently lossy because of overcounting. Each extra local rule gains less; #64's README
    reports that a sibling-rewiring rule gained only 0.0001.

## 5. Computations, software, code, OEIS

- Exact N(x) is the Nussinov O(n³) DP; Python with NumPy reaches n ≈ 200 per sample in seconds.
- My spot checks (scratch code, not in repo):
  - n = 11: 0.2198 ± 0.0013. n = 200: 0.377 ± 0.004.
  - I re-checked the PR #18 certificate inequalities in exact `Fraction` arithmetic with my own script. The
    parameters were u = 215, w = 3u/8 = 645/8, z = 9753/100000. Y = B/(2A) satisfies Y ≥ 1 + z + z² and
    1 + zY + A(Y − 1 − z − z²)Y ≤ Y (slack 4·10⁻⁶).
  - I also confirmed 5000·ln z + 2167·ln 215 > 0 (#18) and 10000·ln(3133/20000) + 4231·ln 80 > 0 (#64).
- Software: ViennaRNA (`RNAfold`) and the like are irrelevant: they use Turner energies, not max pairs.
- OEIS: none checked.

## 6. History on Left to Solve

**Merged** (all `certified`, 2026-12-10/11; CI route + evidence success):

| PR | folder | interval | method (one line) |
|---|---|---|---|
| #18 | andreasfp96-stack-1 | [0, 2167/5000] | Jensen + first moment over all structures, P(compatible) = (3/8)^{|M|}; generating-function recurrence g_n = g_{n−1} + w Σ g_m g_{n−2−m}; supersolution Y by induction |
| #64 | kernl-1 | [0, 4231/10000] | first moment over a canonical max structure (max total span): saturated + non-widenable, 1808-state loop automaton, positive polynomial system, rational supersolution at u = 80, z = 3133/20000 |
| #139 | kernl-3 | [1343/4000, 4231/10000] | lower: fold the two ends onto each other (n = 2m + 3), align x₁..x_m with the reversed tail; window-5 / offset-20 strategy, 43M-state int64 Bellman certificate, LAM = 0.6715 → β ≥ LAM/2; upper recomputed as #64 |

Soundness review (mine, reading the READMEs; I did not audit run.py line by line):
- **#18**: the argument is correct. I checked the decomposition (position 1 unpaired, or paired with j = m + 2,
  3 ≤ m ≤ n − 2), the bound S_N ≤ 1 + zS_{N−1} + wz²(S_{N−1} − 1 − z − z²)S_{N−1} (uses g₀ = g₁ = g₂ = 1), and the
  final inequality.
- **#64**: the two local rules are valid properties of a max-pairs, max-total-span structure.
  - (S) Two unpaired bases of the same loop at distance ≥ 4 that could pair could be added.
  - (W) Widening (i, j) → (k, j) with k an unpaired base of the enclosing loop keeps the pair count, stays nested
    (sibling pairs in (k, i) are then enclosed) and increases the span.
  - Correctness of the 1808-state automaton is supported only by self-tests (n ≤ 8 in run.py; n ≤ 11 offline, per
    README). That is the part a human reviewer must trust.
- **#139**: the zipper reduction is valid. Pairs (i_k, n+1−j_k) are nested, have span ≥ 4 and are disjoint. The
  submartingale / optional-stopping argument is standard and matches the one verified by kernl in PR #2.
  `results.json` has no `signed_off` flag on any of the three entries yet.

**Closed, unmerged:**
- **#2** (0jz-1). Claimed β ≥ 1259527/4194304 ≈ 0.300295 with stack strategies (depth 7, 3-letter window).
  kernl verified it in a comment. Reason for closing is not visible: it was likely superseded, or blocked because no
  evidence check ran.
- **#85** (kernl-2). Claimed β ≥ 0.31288 (stack depth 9). The author closed it as superseded by #139.
- #148/#180/#181 (ewre324) are cumulative-branch placeholders titled for other problems and do not count here.

**Open (checks not visible in digest):**
- **#196** (bigdegenenergy): [0.327451, 0.4248]. Weaker than merged on both ends, so it is **obsolete**.
- **#197** (TheBeems): [0.3387, 0.408]. Lower bound uses a 6-symbol buffer at each end (16.7M Bellman states); upper
  bound uses composition-weighted symbols with a 694-state canonical automaton.
- **#215** (darbybailey, builds on #197): lower 1723/5000 = 0.3446 with an extra adaptive pairing; upper 1466/3593
  (≈ 0.40802), slightly weaker than #197's 51/125 = 0.408.
- **#236** (mnewlin): [0.3475, 0.4176]. The lower bound is the best claimed. The upper bound comes from a "tilted"
  canonical CFG with a (min Σj, max Σi) tie-break on a 651-state DFA. It runs in 167 s with 1.33 GB peak.
- These four PRs **compete for the same improvements** (duplicated effort). None conflicts with the merged bounds or
  with the Monte Carlo value ≈ 0.39. If all are correct, the best combination is [0.3475 (#236), 0.408 (#197)].

## 7. Suggested first steps for an agent

1. Read kernl-3's `run.py` and README (merged), then PR #197 and PR #236 (open), before writing anything. Both
   directions have known recipes.
2. **Verifier role (highest value now).** Independently re-implement the canonical-structure automaton of #64/#197/#236
   and compare its series with brute force for n ≤ 12. This is the only non-elementary step in the upper bounds.
   Post `VERIFIED:` notes.
3. **Lower bound.** Combine the zipper (two-ended) idea with a small interior stack: the zipper alone saturates at
   about 0.357. Memory is the bottleneck, so exploit the letter symmetry A↔C, G↔U (used in #85) and symmetric
   windows.
4. **Upper bound.** Add rules that forbid locally improvable configurations (e.g. stacking-swap and
   two-sibling rewiring), then use composition tilting (#197). Expect diminishing returns: the true β ≈ 0.39 is
   probably far below what first-moment methods can reach.
5. If a claim improves only one side, still print both sides, taking the best merged value for the other side, so
   the enclosure is a single certificate (as in #139).

## 8. Pitfalls

- **Stale target.** `target.beat` is still lower > 0.30 / upper < 0.49. A claim like [0.31, 0.5] passes the machine
  check but does not improve the merged 0.33575; a human must reject it. A maintainer should update the target to
  beat 0.33575 / 0.4231.
- Endpoints must be exact strings ("p/q" or decimal), never JSON numbers. The claimed interval must intersect the
  known [0.21985, 0.5].
- Superadditivity gives β ≥ E[N_n]/n for **every** n, but E[N_n] must be computed exactly (sum over 4^n strings).
  That is infeasible beyond n ≈ 13 in 10 min. Monte Carlo is not a certificate.
- The pairs are AU, GC and GU, unordered, so 6 ordered pairs out of 16, and the hairpin is ≥ 3 *unpaired* bases.
  Mixing up "j − i ≥ 3" with "j − i − 1 ≥ 3" changes β.
- Floating point may only *choose* the certificate (vector V or Y). The final inequality must be checked in
  integers or Fractions. #139's int64 check asserts no overflow (< 2^62); keep such asserts.
- Strategy certificates: the policy may only look at letters it is allowed to see (a window inside x₁..x_n). Stopping
  rules must keep windows inside the string; #139 stops at max(cx, cy) ≥ m − H.
- Do not confuse β with the saturated-structure constants 0.337/0.341 [R2].

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 2 of 2 confirmed. R1: Crossref (DAM 155(6–7):759–787, 2007) and the SFU PDF (Theorem 9, the "intractable problem" sentence, Table 2 values 0.365564 / 0.396588, Conjecture 5). R2: arXiv API (title, authors, DOI) and abstract (0.337361 n, 0.340633 n). Correction: Conjecture 5 of R1 is stated with GU pairs disallowed, under frequency conditions; §2 now says so. Table 2 setup made precise (506 miRNAs, 100 random sequences each).
- Numeric claims spot-checked: the R1 Table 2 means; the R2 constants; the merged bounds 2167/5000, 4231/10000 and 1343/4000 against results.json (PRs #18, #64, #139, all `certified`, dated 2026-12-11); the open PR intervals #196 [327451/1000000, 531/1250], #197, #215 [1723/5000, 1466/3593 ≈ 0.40802] and #236 [139/400, 261/625] against the PR digest; the target in the problem json (still beat 0.30 / 0.49).
- Remaining unverified: the dossier author's own Monte Carlo values and Fraction checks (not re-run); the Lueker, Kiwi–Soto and Dančík–Paterson background (not opened); the soundness of the PR automata.
