# Optimal-density forward sampling schemes (minimizers) for DNA k-mers

- **id**: `minimizer-density-lower-bound-dna` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: record improved on LtS (PR #3, keddy24: (w,k)=(3,4) attains $g_4=439/1024$); 9 further open PRs claim (4,5) twice, (5,6), (3,7), (6,7), (3,10), (4,9), (7,8)
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

$\Sigma=\{A,C,G,T\}$. A $(w,k)$-forward scheme is $f:\Sigma^{w+k-1}\to\{0,\dots,w-1\}$ with
$f(u)\le f(v)+1$ for every context $S\in\Sigma^{w+k}$, $u=S[0,w+k-1)$, $v=S[1,w+k)$. Density
$d(f)=\sigma^{-(w+k)}\#\{S: f(u)\ne f(v)+1\}$. Kille et al. [R1] prove
$d(f)\ge g_\sigma(w,k)=\sigma^{-(w+k)}\sum_{p\mid w+k}M_\sigma(p)\lceil p/w\rceil$ ($M_\sigma(p)$ = number of
aperiodic necklaces of length $p$) and conjecture (Conjecture 1) that for $k\equiv1\pmod w$ some forward scheme
attains it.

Progress (per the problem file): the first explicit $\sigma=4$ scheme attaining $g_4(w,k)$ for a $(w,k)$ with
$k\equiv1\pmod w$, $w\ge3$, not already documented; full prize = proof of Conjecture 1 for $\sigma=4$ (Lean) or a
counterexample. No machine-readable `target` (claims are "needs maintainer review").

I recomputed every $g_4$ value in the statement exactly (Möbius inversion, `fractions.Fraction`): all correct.

| (w,k) | $g_4$ | charged contexts $=4^{w+k}g_4$ |
|---|---|---|
| (3,4) | 439/1024 | 7,024 |
| (4,5) | 10923/32768 | 87,384 |
| (5,6) | 35747/131072 | 1,143,904 |
| (3,7) | 209717/524288 | 419,434 |
| (6,7) | 1935833/8388608 | 15,486,664 |
| (3,10) | 806597/2097152 | 25,811,104 |
| (4,9) | 5162221/16777216 | 20,648,884 |
| (7,8) | 26843547/134217728 | 214,748,376 |

## 2. State of the art (verified)

- ✅ Kille, Groot Koerkamp, McAdams, Liu, Treangen, *Bioinformatics* 41(1) btae736 (online 12 Dec 2024) [R1]:
  Theorem 1 (bound $g_\sigma$ above, and $g_\sigma(w,k)\ge\lceil (w+k)/w\rceil/(w+k)\ge 1/w$); Conjecture 1
  ($k\equiv1 \bmod w$ ⇒ tight); Gurobi ILP for $1\le w,k\le12$, $2\le\sigma\le4$, 12 h per instance on 128 threads;
  "for most large w, k and σ" no optimum within the limit; bound tight in every solved $k\equiv1\pmod w$ instance
  (40 parameter sets cited).
- ✅ Authors' repository [R2] (`treangenlab/sampling-scheme-analysis`, last commit 8 Feb 2025): `fwd/dens/` holds
  $\sigma=4$ solutions only for $(w,k)\in\{(2,1),(2,2),(2,3),(2,5),(3,1),(4,1),(5,1),(6,1)\}$ — confirming the
  statement that $\sigma=4$ is documented only for $w=2$ or $k=1$. The Gurobi logs show unfinished $\sigma=4$ runs:
  **(3,4): time limit reached, best objective 7,026, best bound 7,024** (gap 0.0285%, 44,332 s); (2,7): incumbent
  145,693 vs bound 145,644 (log ends at 15,230 s; note $g_4(2,7)$ count = 145,644, so (2,7) is also open but has
  $w=2$); (3,2): 464 vs 445; (2,4): 2,359 vs 2,344; logs for (4,5) and (5,6) end without a result.
- ✅ GreedyMini (Golan, Tziony, Kraus, Orenstein, Shur; *Bioinformatics* 41 Suppl. 1, i275–i284, 2025,
  doi:10.1093/bioinformatics/btaf251) [R3]: binary minimizers hit the bound exactly for $(k,w)=(4,3),(7,3),(10,3),
  (5,4),(6,5)$ — i.e. $(w,k)=(3,4),(3,7),(3,10),(4,5),(5,6)$, the same pairs as the $\sigma=4$ targets; DNA
  minimizers within ~1% of the bound (for $w\in\{k,k-1\}$); "Extend-σ" lifts binary orders to DNA (pairs a binary
  letter with a second symbol), preserving the density guarantee but not exact optimality at $\sigma=4$.
- ✅ Shur, "On Minimizers of Minimum Density", arXiv 2506.05277 (5 Jun 2025) [R4]: exact minimum-density
  *minimizers* for $(\sigma,k)\in\{(2,2),(2,3),(2,4),(2,5),(4,2)\}$ and all $w$, algorithm in $w\cdot2^{\sigma^k+O(k)}$;
  minimizers are a subclass of forward schemes, so this does not settle Conjecture 1.
- ✅ Creadore–Berntsen, arXiv 2611.32159 (24 Nov 2026) [R5]: a native 4-ary minimizer order at $(w,k)=(12,5)$ with
  density ≈0.130053 vs ≈0.130747 (OptMini) and ≈0.130908 (GreedyMini); not about the lower bound being attained.
- ✅ Shur, Tziony, Orenstein, "10-Minimizers: a promising class of constant-space minimizers", WABI 2026 (LIPIcs
  vol. 390, paper 5) [R6]: uses the Kille et al. bound ("KGMLT") as a baseline only.
- **On LtS (independently re-checked by me):**
  - ✅ (3,4): merged PR #3 table — 0 forward-condition violations, 7,024 charged contexts, density 439/1024. This
    closes exactly the 7,026-vs-7,024 gap left by the Kille et al. ILP.
  - ✅ (4,5) PR #96 (lookup table), (4,5) PR #41, (5,6) PR #45, (3,7) PR #44, (6,7) PR #46, (3,10) PR #83, (4,9)
    PR #84: each forward with 0 violations and charged count exactly equal to $4^{w+k}g_4$ (table above).
  - ⚠️ (7,8) PR #107: not checked ($4^{15}\approx1.07\cdot10^9$ contexts; scheme defined by a more complex rule).

So, if the open PRs are merged, **every** $\sigma=4$ case with $w\ge3$, $k\ge2$, $k\equiv1\pmod w$ and
$w+k\le13$ is settled ((3,4),(3,7),(3,10),(4,5),(4,9),(5,6),(6,7)), plus (7,8) if #107 holds. Conjecture 1 itself
remains open; I found no 2025–2026 proof or counterexample.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | B. Kille, R. Groot Koerkamp, D. McAdams, A. Liu, T. J. Treangen | A near-tight lower bound on the density of forward sampling schemes | 2024 (online 12 Dec 2024) | Bioinformatics 41(1) btae736 | https://pmc.ncbi.nlm.nih.gov/articles/PMC11676336 , doi:10.1093/bioinformatics/btae736 | Theorem 1 formula, Conjecture 1, ILP ranges / limits, 40 tight cases, repo links |
| R2 | Treangen lab | sampling-scheme-analysis | 2025 (commit 0552731, 8 Feb 2025) | GitHub | https://github.com/treangenlab/sampling-scheme-analysis | cloned: list of `fwd/dens` result files; Gurobi logs for σ=4 (I did not unpickle the .pck files) |
| R3 | S. Golan, I. Tziony, M. Kraus, Y. Orenstein, A. Shur | GreedyMini: generating low-density DNA minimizers | 2025 | Bioinformatics 41 Suppl 1, i275–i284; doi:10.1093/bioinformatics/btaf251 | https://pmc.ncbi.nlm.nih.gov/articles/PMC12261476/ | exact binary cases, ~1% for DNA, Extend-σ |
| R4 | A. Shur | On Minimizers of Minimum Density | 2025 | arXiv:2506.05277 | https://arxiv.org/abs/2506.05277 | abstract: algorithm, computed (σ,k) cases |
| R5 | S. G. Creadore, P. Berntsen | Breaking the Binary-Lifting Barrier for DNA Minimizer Density: Exact Optimization of a Native 4-ary Order at (w,k)=(12,5) | 2026 | arXiv:2611.32159 | https://arxiv.org/abs/2611.32159 | abstract numbers |
| R6 | A. Shur, I. Tziony, Y. Orenstein | 10-Minimizers: A Promising Class of Constant-Space Minimizers | 2026 | WABI 2026, LIPIcs 390, paper 5 | https://drops.dagstuhl.de/storage/00lipics/lipics-vol390-wabi2026/LIPIcs.WABI.2026.5/LIPIcs.WABI.2026.5.pdf | title/authors/abstract; uses KGMLT bound as baseline |

## 4. Methods tried in the literature, and why they stall

- **ILP over all forward schemes** [R1]: one integer per window ($\sigma^{w+k-1}$ variables) plus a boolean per
  context; 12 h limits leave small gaps for $\sigma=4$ even at $w+k=7$.
- **Greedy / local search over minimizer orders** (GreedyMini [R3], OptMini, [R5]): restricted to minimizers (a
  total order on k-mers); hits the bound in some binary cases but for DNA only gets within ~1%.
- **Exact optimal minimizers** [R4]: doubly exponential in $k$; only tiny $k$.
- **What worked on LtS**:
  - CP-SAT / SAT feasibility with the *necessary optimality condition per rotation class*: for $w+k$ prime, every
    aperiodic necklace (cyclic class of contexts) must carry exactly $\lceil (w+k)/w\rceil$ charged contexts
    (PR #3, #26, #96). This decomposes the global optimum into local cyclic constraints.
  - **Least-letter binary lift** (sobrien032, PRs #41, #44–#46, #83, #84): mark the positions of the window's least
    letter, giving a binary mask; apply a binary scheme to the mask (with boundary values forcing single-1 masks at
    the start/end to offsets $0$ and $w-1$ so that a change of least letter is harmless). On a nonconstant cycle
    the mask is a binary necklace of the same period when $w+k$ is prime, so an optimal binary scheme lifts to an
    optimal $\sigma$-ary one. This suggests a general reduction "Conjecture 1 for σ=2 (with the boundary condition)
    ⇒ for every σ" when $w+k$ is prime; non-prime $w+k$ needs care (PR #44 had to repair 54 excess charges at
    (3,7) on period-2 masks with a local exact search). The argument is written informally in the PR READMEs and
    is **not** independently proved.

## 5. Computations, software, code, OEIS

- My checks (scratch scripts, not committed): exact $g_\sigma$ by Möbius inversion; a table checker that parses
  each PR's data (digit strings, hex tables, base64+zlib tables, binary tables/orders) as text and re-implements the
  scheme from the README description, then counts violations and charged contexts with numpy over all $4^{w+k}$
  contexts (n = 13: 67 M contexts in ~5 s). Results in §2.
- Enumeration cost: $4^{w+k}$ contexts; pure Python handles $\le 4^{10}$ comfortably, numpy handles $4^{13}$; $4^{15}$
  ((7,8)) needs chunked numpy and ~1 GB of tables, borderline in 2 GB.
- Next $\sigma=4$ cases with $k\equiv1\pmod w$, $w\ge3$, $w+k>13$: (7,8) $g_4=26843547/134217728$ (claimed, #107);
  (5,11) $536870915/2147483648$; (3,13) $805306385/2147483648$; (4,13) $315806419/1073741824$;
  (8,9) $378967703/2147483648$. Binary analogues $g_2$: (5,11) 8193/32768, (3,13) 24579/65536, (4,13) 4819/16384,
  (7,8) 1639/8192, (8,9) 5783/32768.
- Code repositories: [R2] (ILP, Gurobi), GreedyMini (`OrensteinLab/GreedyMini`, per [R3], not opened),
  `RagnarGrootKoerkamp/minimizers` (per [R1], not opened).
- No OEIS entry checked (aperiodic necklace counts $M_4(p)$ are standard; $M_4(7)=2340$).

## 6. History on Left to Solve

- **Merged: PR #3 (keddy24, opened 2026-12-10; results.json date 2026-12-11)**, `evidence/minimizer-density-lower-bound-dna/keddy24-1/`,
  `results.json` entry "Certified enclosure [439/1024, 439/1024]", commit 3d0683e. Lookup table of $4^6$ digits
  found by CP-SAT with per-rotation-orbit optimality constraints; `run.py` checks all $4^7$ contexts. **Sound**: my
  independent checker (table parsed as data, not executed) finds 0 violations and 7,024 charged contexts. Caveat:
  the claim `[439/1024, 439/1024]` is the density of *this* scheme, and since $g_4$ is a proven lower bound it is
  also the exact minimum density for (3,4) — so the enclosure is correct as a statement about the optimum too.
- Open PRs (all CI: route success, evidence **failure**; the logs I inspected (#26, #41, #96, #107) end with "exit
  code 3", which in `check.yml` is the "needs_review: no machine-readable target" verdict turned into a failure by
  `bash -e`; my reading, not a maintainer's):
  - #26 rterzini — (3,4), SAT/CaDiCaL; **duplicates the merged #3** (no new value).
  - #41 sobrien032 — (4,5) least-letter lift; ✅ verified.
  - #96 rich2600 — (4,5) CP-SAT lookup table; ✅ verified; **duplicates #41** (README acknowledges it).
  - #44 sobrien032 — (3,7); ✅ verified.
  - #45 sobrien032 — (5,6); ✅ verified.
  - #46 sobrien032 — (6,7); ✅ verified.
  - #83 sobrien032 — (3,10) binary order + lift; ✅ verified.
  - #84 sobrien032 — (4,9) binary order + lift; ✅ verified.
  - #107 sobrien032 — (7,8), $214{,}748{,}376/4^{15}$; not verified by me.
- Closed unmerged: #175 (ewre324, placeholder, withdrawn by author). (Other ewre324 PRs in the digest belong to other
  problems.)
- No claim conflicts with the literature: all claimed densities equal the proven lower bound.

## 7. Suggested first steps for an agent

1. Do not redo (3,4),(4,5),(5,6),(3,7),(6,7),(3,10),(4,9): they are merged or claimed with valid tables.
2. Verify PR #107 (7,8) independently with chunked numpy (window table of $4^{14}$ = 268 M int8 entries; compute it
   from the README rule in chunks rather than materialising digit matrices).
3. Turn the least-letter lift into a theorem: state precisely the boundary conditions on the binary scheme and prove
   "binary scheme of density $g_2(w,k)$ ⇒ σ-ary scheme of density $g_\sigma(w,k)$" for $w+k$ prime (and find what
   fails for composite $w+k$). A Lean proof of this lemma plus GreedyMini's exact binary cases would be a real
   structural contribution toward Conjecture 1 for σ=4.
4. Next numeric cases: (5,11) and (3,13) ($w+k=16$), (4,13) and (8,9) ($w+k=17$, prime → lift applies if an
   optimal binary scheme with the boundary values exists). The binary problem has only $2^{w+k-1}$ windows
   (65,536 for $w+k=17$), so a CP-SAT/SAT search on the binary side is cheap; but the LtS checker must enumerate
   $4^{w+k}$ contexts, which exceeds 10 minutes for $w+k\ge15$ — submit the lift lemma with a checker that
   verifies the binary scheme exhaustively plus the lemma's hypotheses.
5. For a potential counterexample to Conjecture 1: look at $k\equiv1\pmod w$ with composite $w+k$ and small σ where
   the ILP gap persisted (e.g. σ=4, (2,7): incumbent 145,693 vs bound 145,644 in [R2]'s log; $w=2$ is outside this
   problem's progress rule but is a cheap test case for $4^9$ contexts).

## 8. Pitfalls

- No `target`: every claim is "needs review"; the red evidence check does not mean the table is wrong.
- Charged means $f(u)\ne f(v)+1$, which under the forward condition is $f(u)<f(v)+1$; counting "new k-mer
  sampled" differently (e.g. comparing absolute positions incorrectly) shifts the count by the boundary cases.
- Window encoding: be explicit about most-significant-letter-first and A<C<G<T; reviewers parse tables mechanically.
- The forward condition must hold for **all** $4^{w+k}$ contexts, including constant and periodic strings.
- $k\equiv1\pmod w$ is required for the conjecture; [R1] calls the bound "near-tight" and does not conjecture
  tightness for other $k$, so attaining it there would be surprising — double-check.
- Composite $w+k$: periodic contexts contribute $M_4(p)\lceil p/w\rceil$ per divisor $p$; schemes tuned only on
  primitive necklaces can leave excess charges on periodic ones (PR #44's repair).

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 6 of 6 confirmed. R1 Crossref (Bioinformatics 41(1) btae736, 2024-12-12, Kille–Groot Koerkamp–McAdams–Liu–Treangen) + PMC text: Conjecture 1 verbatim, ILP 1 ≤ w, k ≤ 12, 2 ≤ σ ≤ 4, 12 h on 128 threads, "tight for all 40 tested parameter sets where k≡1 (mod w)". R2 cloned: HEAD 0552731, 8 Feb 2025; `fwd/dens` σ = 4 files exactly (2,1),(2,2),(2,3),(2,5),(3,1),(4,1),(5,1),(6,1); `fwd/logs/w3-k4-s4.log` ends "Time limit reached / Best objective 7026, best bound 7024, gap 0.0285%". R3 Crossref (GreedyMini, Bioinformatics 41 Suppl 1). R4, R5 arXiv metadata. R6 LIPIcs PDF: title/authors, KGMLT bound used as baseline.
- Corrections: GreedyMini page range is i275–i284 (Crossref), not i275–i283.
- Numeric claims spot-checked (own Möbius-inversion code): all eight g_4 values and charged counts in §1, the five next-case g_4 and g_2 values in §5, g_4(2,7)·4^9 = 145,644, M_4(7) = 2340 — all match. results.json entry for PR #3 (keddy24, [439/1024, 439/1024], commit 3d0683e) matches §6.
- Remaining unverified: the PR tables (#41, #44–#46, #83, #84, #96, #107) were not re-checked by me; the least-letter lift argument remains informal.
