# Transposition diameter of S_18: is TD(18) = 10 or 11?

- **id**: `transposition-diameter-s18` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: open (1 PR, a withdrawn placeholder; nothing merged)
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

A block transposition $t(i,j,k)$, $1\le i<j<k\le n+1$, exchanges the adjacent blocks $\pi_i\dots\pi_{j-1}$ and
$\pi_j\dots\pi_{k-1}$. $d_t(\pi)$ = minimum number of transpositions sorting $\pi$; $TD(n)=\max_{\pi\in S_n}d_t(\pi)$.

Known (and re-checked in [R1]): $10\le TD(18)\le 11$.
- Lower: $TD(n)\ge\lfloor (n+1)/2\rfloor+1$ for $n\ge12$ (for even $n$ this is the reverse permutation
  $[n\,n{-}1\cdots1]$, whose distance is $\lfloor n/2\rfloor+1$ — Meidanis–Walter–Dias; for odd $n\ge13$
  Elias–Hartman). At $n=18$: $10$. Also $TD(18)\ge TD(17)=10$.
- Upper: Eriksson et al. $TD(n)\le TD(n-3)+2$ ($n\ge9$) with $TD(15)=9$ gives $11$; the general bound
  $\lfloor(2n-2)/3\rfloor=11$ agrees.

Question: determine $TD(18)$. Progress: (a) explicit $\pi\in S_{18}$ with $d_t(\pi)=11$ (⇒ $TD(18)=11$), or
(b) a replayable exhaustive certificate that all $\pi$ have $d_t\le10$. Secondary: for any $n$, an explicit $\pi$
with $d_t(\pi)\ge\lfloor(n+1)/2\rfloor+2$. No machine-readable `target` (needs maintainer review).

The statement's facts all match [R1] (see §2). One nuance: the statement writes "$TD(n)\ge\lfloor (n+1)/2\rfloor+1$
for $n\ge 12$ (reverse permutation / Elias–Hartman)"; [R1] says Elias–Hartman proved it for odd $n\ge13$ and for
even $n$ it is the reverse-permutation bound, so it holds for every $n\ge12$ — consistent.

## 2. State of the art (verified)

All ✅ items were read in the text of [R1] (arXiv 2609.17493 v3, 3 Oct 2026); the original papers were not opened
unless stated.

- ✅ Eriksson, Eriksson, Karlander, Svensson, Wästlund, "Sorting a bridge hand", *Discrete Math.* 241 (2001)
  289–300: determined $TD(n)$ for $1\le n\le15$ (exhaustive Cayley graphs for $n\le10$, filtered toric-class searches
  for $11\le n\le13$: $TD(11)=6$, $TD(12)=7$, $TD(13)=8$ via five torically inequivalent permutations needing 8
  moves); recurrence $TD(n)\le TD(n-3)+2$ for $n\ge9$; $TD(n)\le\lfloor(2n-2)/3\rfloor$ for $n\ge9$; $TD(14)$, $TD(15)$
  attained by the reverse permutation and an explicit hard permutation respectively (as summarised in [R1]).
- ✅ Korchmaros (PhD thesis 2015, arXiv 1504.02157 — title/author/date checked): completed the recurrence proof
  (toric invariance) and observed $TD(17)=10$ (lower and upper bounds both 10).
- ✅ Bafna–Pevzner: $d_t(\pi)\ge (n+1-c_{odd}(\pi))/2$ (cycle graph); $TD(n)\le\lfloor 3n/4\rfloor$.
- ✅ Lu–Yang (SIAM J. Discrete Math. 24(4), 2010) claimed $TD(n)\ge(17n+1)/33$; Cunha, Kowada, Hausen,
  de Figueiredo (SIAM J. Discrete Math. 27(4), 2013, "Advancing the transposition distance and diameter through
  lonely permutations") showed the computation was wrong; best general lower bound is back to
  $\lfloor(n+1)/2\rfloor+1$.
- ✅ **Silva, Kowada, Rocco, Walter, arXiv 2609.17493** (v1 15 Sep, v3 3 Oct 2026) [R1]: $TD(16)=9$ by a GPU-assisted
  exhaustive search over "twisted bracelets" (orbits of a twisted dihedral action on cyclic-target pairs), with
  fixed-point contraction and cycle-structure reductions; corollaries $TD(19)=11$ and
  $TD(n)\le\lfloor(2n-2)/3\rfloor-1$ for $n\equiv1\pmod3$, $n\ge16$. Conclusion, verbatim: "Among the diameters TD(n)
  with n ≤ 19, only TD(18) remains undetermined, making it a natural next target for a systematic approach using the
  twisted-bracelet framework".
- ✅ Hardware in [R1]: 4× RTX 4080 SUPER, EPYC 7C13, 128 GiB; ~7 h certificate emission, ~2 h CPU-only check;
  certificate ~90 GB (repository README [R2]).
- ✅ Web search (2026-12-11) found nothing after [R1] settling $TD(18)$.

Known values: $TD(n)$ for $n=1..19$ except 18; in particular 12:7, 13:8, 14:8, 15:9, 16:9, 17:10, 19:11. Every known
value equals $\lfloor(n+1)/2\rfloor+1$ for $n\ge13$ (my observation from these values), so the "pattern" prediction
is $TD(18)=10$; $TD(18)=11$ would be the first $n\ge13$ exceeding the lower-bound formula.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | L. A. G. Silva, L. A. B. Kowada, N. R. Rocco, M. E. M. T. Walter | Twisted Bracelets for Sorting by Transpositions: the Transposition Diameter of S_16 | 2026 (v3 3 Oct) | arXiv:2609.17493 | https://arxiv.org/abs/2609.17493 | abstract; intro history; Thm 7.5, Cor. 7.6–7.7 (PDF v3 numbering); conclusion sentence on TD(18); bibliography entries; hardware/timings (paper: certificate ≈ 92 GB) |
| R2 | same | td16: GPU-assisted proof of the transposition diameter of S16 | 2026 | GitHub | https://github.com/luizaugustogarcia/td16 | README: Java 21 + Maven, CUDA JNI emitter, CPU checker, RocksDB certificate (~90 GB), Apache-2.0, no mention of n=18 |
| R3 | A. Korchmaros | Combinatorial properties of block transpositions on symmetric groups | 2015 | PhD thesis; arXiv:1504.02157 | https://arxiv.org/abs/1504.02157 | title/author/date only; TD(17)=10 via R1 |
| R4 | H. Eriksson, K. Eriksson, J. Karlander, L. Svensson, J. Wästlund | Sorting a bridge hand | 2001 | Discrete Math. 241(1–3), 289–300 | doi:10.1016/S0012-365X(01)00150-9 | bibliographic data confirmed via Crossref (second agent); ⚠️ content via R1 |
| R5 | I. Elias, T. Hartman | A 1.375-approximation algorithm for sorting by transpositions | 2006 | IEEE/ACM TCBB 3(4), 369–379 | doi:10.1109/TCBB.2006.44 | bibliographic data confirmed via Crossref (second agent); ⚠️ lower bound via R1 |
| R6 | L. F. I. Cunha, L. A. B. Kowada, R. A. Hausen, C. M. H. de Figueiredo | Advancing the transposition distance and diameter through lonely permutations | 2013 | SIAM J. Discrete Math. 27(4), 1682–1709 | doi:10.1137/120899753 | bibliographic data confirmed via Crossref (second agent); ⚠️ content via R1 |
| R7 | L. Lu, Y. Yang | A lower bound on the transposition diameter | 2010 | SIAM J. Discrete Math. 24(4), 1242–1249 | doi:10.1137/080741860 | bibliographic data confirmed via Crossref (second agent); ⚠️ refuted claim, via R1 |
| R8 | J. Meidanis, M. E. M. T. Walter, Z. Dias | Transposition distance between a permutation and its reverse | 1997 | Proc. 4th South American Workshop on String Processing, 70–79 | — | bibliographic data confirmed via Crossref (second agent); ⚠️ content via R1 |

## 4. Methods tried in the literature, and why they stall

- **Exhaustive BFS on the Cayley graph**: feasible to $n\approx10$ ($10!=3.6\cdot10^6$); hopeless beyond.
- **Toric equivalence classes** (Eriksson et al.; Hausen et al.; Korchmaros): distance is invariant under coupled
  cyclic shifts of positions and values, reducing the space by roughly a factor $n+1$; enough up to $n=13$ in 2001.
- **Upper-bound recurrence** $TD(n)\le TD(n-3)+2$: transfers exact small values upward; gives the 11 at $n=18$ from
  $TD(15)=9$. Improving it at 18 needs a new exact value at 15 (impossible, $TD(15)=9$ is exact) or a direct
  argument.
- **Twisted bracelets + GPU** [R1]: generates extended-toric classes directly, prunes by cycle structure and fixed
  points, stores one sorting sequence per class (≤9 moves for $n=16$). For $n=18$ the raw space is
  $18!/16!=306$ times larger than for $n=16$ before symmetry (my arithmetic), i.e. very roughly hundreds of GPU-days
  and a certificate of tens of TB at the [R1] scale; outside the LtS sandbox and the 10-minute checker.
- **Lower-bound constructions**: reverse permutation ($\lfloor n/2\rfloor+1$), Elias–Hartman's odd-$n$ family
  ($\lfloor(n+1)/2\rfloor+1$); Lu–Yang's claimed linear improvement was erroneous. No $\pi$ with
  $d_t(\pi)\ge\lfloor(n+1)/2\rfloor+2$ is known for any $n$.

## 5. Computations, software, code, OEIS

- [R2] `luizaugustogarcia/td16`: GPU emitter (Java + CUDA JNI) and an independent CPU checker; RocksDB certificate
  (~90 GB) downloadable from `https://td16.s3.us-east-2.amazonaws.com/certificate.tar` (link from [R1]'s bibliography;
  not downloaded).
- Exact distance of one permutation: IDA* with the Bafna–Pevzner bound $\lceil (n+1-c_{odd})/2\rceil$, using that a
  transposition changes $c_{odd}$ by $-2, 0, +2$; proving $d_t=11$ at $n=18$ requires showing no 10-move sequence,
  i.e. a search where at most $10-\frac{19-c_{odd}}{2}$ moves may be non-2-moves. For a permutation with
  $c_{odd}=1$ the bound is 9, so at most one move may fail to be a 2-move — this is what makes route (a)
  plausible inside 10 minutes for hard instances (as the verify_note says).
- No OEIS entry was opened; I do not cite an A-number.

## 6. History on Left to Solve

- Merged: none.
- PR #144 (closed, ewre324, 2026-12-11): part of a cumulative placeholder branch; withdrawn by its author ("not a
  genuine verified solution"). No content of value.
- No open PRs, no duplicated or conflicting claims.

## 7. Suggested first steps for an agent

1. Build and validate an exact $d_t$ solver in Python: cycle graph, $c_{odd}$, IDA* with the Bafna–Pevzner bound and
   toric-class canonicalisation; validate on $TD(n)$ for $n\le 9$ (BFS), on the reverse permutation
   ($\lfloor n/2\rfloor+1$) and on the hard $n=13$ / $n=15$ permutations if you can find them in [R4]/[R5].
2. Route (a), searching for $d_t=11$ at $n=18$: candidates must have the BP bound tight-ish: $c_{odd}(\pi)$ minimal
   (1 or 3), and must resist "2-moves". Generate candidates by extending hard 17-permutations (distance 10), by
   products/concatenations of Elias–Hartman gadgets, and by local search maximising a cheap upper-bound proxy
   (e.g. greedy/1.375-approx sorting length) before running the exact solver. Expect most to come out at 10.
3. Secondary frontier is equivalent in spirit: any $n$ with a permutation at $\lfloor(n+1)/2\rfloor+2$ would break
   the pattern; small $n$ (14, 16) are fully settled ($TD=8,9$), so the first possible places are $n=18$ and
   $n\ge20$.
4. Route (b) is not realistic in the sandbox; if pursued, read [R1] §5–7 and [R2], and plan chunked verification.
5. Keep any 11-move sorting sequence you claim, and a search-tree certificate for "no 10-move sequence" when the
   plain search exceeds 10 minutes (required by the verify_note).

## 8. Pitfalls

- Use the exact operation of the statement (block interchange of *adjacent* blocks, no reversal); "transposition" in
  group theory (swap of two elements) is a different problem.
- Indices: $t(i,j,k)$ with $1\le i<j<k\le n+1$; off-by-one errors in $k$ (allowing $k=n+1$) change the reachable set.
- Many papers frame sorting on the framed permutation $(0,\pi_1,\dots,\pi_n,n+1)$ or as $N$-cycles with $N=n+1$
  ([R1] uses $N=17$ for $S_{16}$); keep conventions consistent with the checker.
- The BP bound uses odd cycles of the cycle graph, including 1-cycles (adjacencies). Getting $c_{odd}$ wrong breaks
  the pruning soundness silently.
- A claimed $d_t=11$ needs both a replayable 11-move sorting sequence and a proof that 10 is impossible; the second
  half is the hard one.
- No `target`: claims are reviewed by a maintainer.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 8 of 8 confirmed. R1, R3: arXiv API. R1: PDF v3. R2: GitHub README. R4–R8: Crossref.
  - R1 PDF: Eriksson et al. history (TD(11) = 6, TD(12) = 7, five torically inequivalent 13-permutations); the Meidanis–Walter–Dias and Elias–Hartman lower bounds; Korchmaros's TD(17) = 10; the Lu–Yang refutation by Cunha et al.; Theorem 7.5 TD(16) = 9; Corollary 7.6 TD(19) = 11; Corollary 7.7; the sentence "only TD(18) remains undetermined"; the hardware and timings (≈ 92 GB in the paper, ≈ 90 GB in the README).
- Corrections:
  - The theorem numbers in the R3 table row (formerly "Thm 41, Cor. 42–43") changed to the PDF v3 numbering 7.5 / 7.6–7.7.
  - The R4–R8 rows had five cells instead of seven; they are now completed with DOIs and the Crossref confirmation.
- Numeric claims spot-checked: ⌊(2·18−2)/3⌋ = 11; ⌊19/2⌋+1 = 10; 18!/16! = 306; Bafna–Pevzner bound (19−1)/2 = 9 for c_odd = 1; TD(19) ≤ TD(16)+2 = 11.
- Remaining unverified: the content of R4–R8, which is taken only via R1.
