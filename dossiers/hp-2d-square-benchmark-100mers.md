# Lowest-energy folds of the standard 2D HP benchmark 100-mers

- **id**: `hp-2d-square-benchmark-100mers` · **challenge**: protein-rna-folding · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 open PRs, 1 closed placeholder, none merged). The S85 part is in fact settled: see the warning below and §2.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

> **Key finding.** For S85 the best known energy −53 is **provably optimal** by an elementary
> argument, so the S85 target "exhibit a fold with E ≤ −54" cannot be met. S85 has h = 59 H residues and
> 49 H–H chain bonds. Any 59 lattice points have at most 2h − ⌈2√h⌉ = 118 − 16 = 102 nearest-neighbour
> pairs. So the number of topological contacts C is at most 102 − 49 = 53, and a fold with C = 53 exists.
> Two open PRs (#14, #199) make this argument. I recomputed it and checked the PR #14 fold independently
> (see §5). Only S100a (−48) and S100b (−50) remain open.

## 1. The problem, precisely

The model is Dill's HP model on the square lattice Z². A fold is a self-avoiding walk. The energy is E = −C,
where C is the number of non-consecutive H–H pairs on neighbouring lattice sites.
Three sequences are given (expanded from the run-length encodings of Lesh–Mitzenmacher–Whitesides 2003, Table 1):

| name | length | #H | #H–H chain bonds | best known E (per problem file) | target |
|---|---|---|---|---|---|
| S100a | 100 | 55 | 39 | −48 | C ≥ 49 |
| S100b | 100 | 56 | 39 | −50 | C ≥ 51 |
| S85 | 85 | 59 | 49 | −53 | C ≥ 54 |

I recounted #H and the bonds with a small script. I also checked that the three strings in the statement are
exactly the expansions of the LMW Table 1 run-length codes (all three match: [R1]).

Progress counts as either of:
- (a) an explicit fold beating any one record;
- (b) "harder": a certificate that −48, −50 or −53 is optimal.

Ambiguities and errors in the statement:
- **S85 is already settled** (see the box above), so its "improve" target is impossible. Its "prove optimal"
  alternative needs only the elementary bound. The statement's "trivial parity bound E ≥ −58 for S85" is far
  weaker than the edge-count bound E ≥ −53.
- **Attribution.** The statement says S85 comes "from Unger–Moult". LMW 2003 attribute S85 to König & Dandekar
  (BioSystems 1999, their ref. [13]) and Liang & Wong 2001 [16]. Shmygelska–Hoos also take sequence 9 (the 85-mer)
  from König & Dandekar. The 100-mers come from Ramakrishnan et al. (J. Chem. Phys. 1997) and were also used by
  Bastolla et al. 1998 [R1, R2].
- **Credit for the records.** LMW (RECOMB 2003) report −53/−48/−50 with pull-move tabu search. But Hsu, Mehra,
  Nadler & Grassberger (arXiv cond-mat/0208042, v1 Aug 2002; J. Chem. Phys. 118 (2003) 444) also report many
  E = −53 conformations for the 85-mer and "several hundred" hits of E = −48 for the first 100-mer with nPERM. They
  attribute the first E = −50 for the second 100-mer to an earlier paper (their ref. [14]) [R3]. So −48 and −53
  appeared independently and contemporaneously.
- **No machine target.** The problem file has no machine-readable `target` field, so the checker
  (`tools/biology_claim.py`) gives any certified claim exit status 3 (`needs_review`). A maintainer decides.
  `verify_note` describes a dedicated fold checker (contact count ≥ 49/51/54), but the repository pipeline only
  compares intervals.

## 2. State of the art (verified)

- ✅ S85: the best known E = −53, found by Hsu et al. with nPERMis [R3] and by LMW with pull-move tabu search [R1].
  It improves the "conjectured" −52 of König & Dandekar / Liang & Wong. König & Dandekar's GA reached only −47 [R1].
- ✅ S85: **−53 is optimal.** C ≤ (max edges among 59 points of Z²) − 49 = 102 − 49 = 53. The maximum-edge count
  2h − ⌈2√h⌉ is the Harary–Harborth (1976) extremal-animal value. I opened only secondary sources for it
  ([R7] confirms that Harary–Harborth found these extremal values). A self-contained proof is easy: put h points in
  r rows and c columns, so rc ≥ h. Horizontal adjacencies number at most h − r and vertical ones at most h − c, so
  there are at most 2h − (r + c) ≤ 2h − ⌈2√h⌉ edges. For h = 59, r + c ≥ ⌈2√59⌉ = 16.
  - The argument appears in PR #14 (andreasfp96-stack) and PR #199 (bigdegenenergy). I re-derived it and recounted
    the numbers myself.
  - I found no published statement of S85 optimality in the sources I opened. The literature still calls −53 "best
    known" (Shmygelska–Hoos Table 1 marks it best known, not provably optimal [R2]).
- ✅ S100a: best known E = −48 (LMW 2003 [R1]; Hsu et al. nPERM [R3]). It is reproduced by Wang–Landau sampling,
  FRESS and PERM in the comparison table of Wüst, Li & Landau (J. Stat. Phys. 144 (2011) 638) [R4]. The previous
  best was −47 (Bastolla et al.).
- ✅ S100b: best known E = −50 (LMW [R1]; Hsu et al., who credit the first −50 to an earlier paper [R3]). Wüst & Landau
  call it the believed ground state ("ground states of sequence 2D100b are believed to have an energy E = −50") [R5].
  The previous best was −49.
- ✅ No optimality proof for S100a or S100b in the sources I opened.
  - CPSP-tools (Mann, Will, Backofen 2008), the standard H-core method for proven optimal HP folds, handles only the
    3D cubic and FCC lattices; 2D square appears only in its viewer [R6].
  - Variational annealing (Khandoker, Inack, Hibat-Allah, Mach. Learn.: Sci. Technol. 6 (2025) 035023, arXiv:2502.20632)
    treats chains of at most 60 beads [R8].
- ✅ Elementary upper bounds for the 100-mers, from my own computation with the edge bound above:
  - S100a: h = 55, 39 H–H bonds, so C ≤ 2·55 − 15 − 39 = 56.
  - S100b: h = 56, 39 bonds, so C ≤ 112 − 15 − 39 = 58.
  - These are weaker than the parity bounds quoted in the problem file (C ≤ 55 and C ≤ 56, "our computation" per the
    problem file). Gaps to the records: 7 (S100a) and 6 (S100b).
- ⚠️ No report of a fold below −48 / −50 was found in a broad web search, which included Wang–Landau and PERM
  reviews. That does not prove none exists.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | N. Lesh, M. Mitzenmacher, S. Whitesides | A complete and effective move set for simplified protein folding | 2003 | RECOMB'03 (ACM) | https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf | Table 1 RLE sequences (match statement); −53/−48/−50; S85 history (−52 conjectured by König–Dandekar, −47 GA); success rates 26%/2%/1% of 100 runs |
| R2 | A. Shmygelska, H. H. Hoos | An improved ant colony optimisation algorithm for the 2D HP protein folding problem | 2003 | Advances in Artificial Intelligence (Canadian AI 2003), LNCS 2671, pp. 400–417, doi:10.1007/3-540-44886-1_30 (verified via Crossref) | https://www.cs.ubc.ca/~hoos/Publ/ShmHoo03.pdf | Table 1: seq 9 (85) −53, seq 10 (100) −50, seq 11 (100) −48, "optimal or best known"; seq 9 from König–Dandekar, 10–11 from Ramakrishnan et al.; PERM column −53/−50/… |
| R3 | H.-P. Hsu, V. Mehra, W. Nadler, P. Grassberger | Growth algorithms for lattice heteropolymers at low temperatures | 2003 | J. Chem. Phys. 118, 444 (doi:10.1063/1.1522710) | https://arxiv.org/abs/cond-mat/0208042 | nPERM hits −48 (100-mer #1) every ~2.6 min, −50 (100-mer #2) 7 times, many −53 for the 85-mer |
| R4 | T. Wüst, Y. W. Li, D. P. Landau | Unraveling the beautiful complexity of simple lattice model polymers and proteins using Wang–Landau sampling | 2011 | J. Stat. Phys. 144, 638–651 | https://arxiv.org/abs/1301.3466 | Table I: 2D100a −48 (WLS, FRESS, PERM), 2D100b −50 |
| R5 | T. Wüst, D. P. Landau | Versatile approach to access the low temperature thermodynamics of lattice polymers and proteins | 2009 | Phys. Rev. Lett. 102, 178101 | https://arxiv.org/abs/1503.04433 | "ground states of 2D100b are believed to have E = −50"; table −48/−50 |
| R6 | M. Mann, S. Will, R. Backofen | CPSP-tools – exact and complete algorithms for high-throughput 3D lattice protein studies | 2008 | BMC Bioinformatics 9:230 | https://pmc.ncbi.nlm.nih.gov/articles/PMC2396640/ | cubic and FCC only; H-core + constraint threading gives optimality proofs |
| R7 | G. Malen, É. Roldán, R. Toalá-Enríquez | Extremal {p,q}-animals | 2021 | arXiv | https://arxiv.org/abs/2109.05331 | abstract: Harary–Harborth (1976) found extremal edge values of Euclidean animals (formula itself: ⚠️ seen only in secondary search snippets; proof above is self-contained) |
| R8 | S. A. Khandoker, E. M. Inack, M. Hibat-Allah | Lattice protein folding with variational annealing | 2025 | Mach. Learn.: Sci. Technol. 6, 035023 | https://arxiv.org/abs/2502.20632 | 2D HP, up to 60 beads |

## 4. Methods tried in the literature, and why they stall

- **Stochastic search**: GA, evolutionary MC, ACO, MSOE, tabu search with pull moves, PERM/nPERM, Wang–Landau, FRESS,
  replica exchange, deep RL and variational annealing.
  - All of them converge on −48/−50/−53 and none improves them.
  - For the 100-mers, hits are rare: LMW found the record in only 2% (S100a) and 1% (S100b) of 100 tabu runs of
    hours each [R1].
  - Hsu et al. found −50 only 7 times in long nPERM runs [R3].
  - The landscapes have huge degeneracy at E_min + 1. That suggests the records are optimal or nearly so, but it
    proves nothing.
- **Exact methods**:
  - The H-core approach of Backofen–Will enumerates maximally compact H-cores and threads the chain through them.
    It proves optimality in 3D cubic/FCC [R6].
  - In 2D the optimum of these 100-mers is far from a maximally compact core: the record is 7 contacts below the
    trivial bound. So core enumeration must go down several "core-defect" levels, and the number of candidate cores
    explodes. This is the likely reason no 2D proof exists. (That last sentence is my assessment, not a literature
    claim.)
- **Upper bounds**: parity (bipartite) counting and the edge/isoperimetric bound. Both ignore the chain geometry
  (P residues inside the H-core, loops, chain ends), so they leave gaps of 6–8 contacts for the 100-mers.

## 5. Computations, software, code, OEIS

- **Independent check (this dossier).** I expanded the RLE strings of [R1] and compared them with the statement
  (identical).
  - The S85 fold of PR #14, in moves from (0,0) with R/L/U/D = ±x/±y, is
    `RUURULLDDLDLLURURULURULLDDDLDDDRRRRRDRDDLULULLLDRRDRDLLULLUULUUUUURULLDLDRDLDRDLDRDR`
    (84 moves). My own checker, not the PR's code, finds it self-avoiding with exactly **53** H–H contacts.
  - Edge bounds computed: S85 C ≤ 53, S100a C ≤ 56, S100b C ≤ 58.
- Software:
  - LMW's pull-move tabu code (HuGS) was available "for research purposes" on request (2003) [R1].
  - CPSP-tools covers 3D only [R6].
  - PERM variants are described in [R3]. No 2D exact solver was found.
- OEIS: none relevant (not checked).

## 6. History on Left to Solve

- **Merged**: none (nothing in `results.json`, no `evidence/hp-2d-square-benchmark-100mers/` on main).
- **Open PRs**:
  - **#14** (andreasfp96-stack, 2026-12-10).
    - Claims S85 optimality via the edge bound plus an explicit C = 53 fold.
    - CI: route success, evidence **failure**. The reason is not visible in the digest; it is likely related to the
      missing `target`, since a missing target gives exit 3.
    - The mathematics is correct (re-derived here).
  - **#199** (bigdegenenergy, 2026-12-11).
    - Claims interval ["53","53"] for S85, with the same rows/columns argument.
    - The PR body reports a local `needs_review` (no target). CI checks are not visible in the digest.
    - This **duplicates #14**.
- **Closed**: #156 (ewre324). The author withdrew it as a placeholder. Other ewre324 PRs (#136–#181) that touch this
  folder are cumulative-branch artefacts and do not count here (coordinator note).
- **Conflicts**: none. Both live claims agree with each other and with the literature. Neither touches S100a/S100b.

## 7. Suggested first steps for an agent

1. **Do not spend effort on S85.** It is closed: a maintainer should accept #14 (or #199), reword the problem to drop
   S85, and add a `target` field. Flagged to the coordinator.
2. **Search for S100a/S100b folds offline.** The 10-minute sandbox limit applies only to `run.py`, which merely needs
   to replay a fold and count contacts. Port pull moves (LMW) or nPERMis (Hsu et al.) to NumPy/C and run long
   searches.
   - Realistic expectations: decades of work have reproduced −48/−50 but never beaten them, so a better fold is
     unlikely.
3. **Upper bounds: combine the parity and edge constraints.**
   - Contacts only join even/odd H. Each internal H has ≤ 2 free neighbours, chain ends 3.
   - H-sets must be lattice animals, and P residues inside the H-core cost contacts.
   - Each sequence has 3–4 long P-runs (11P, 9P, 8P) that must loop outside the core. Run an exact "max-contacts
     over H-core shapes with r rows × c columns" bound.
   - Aim first to shave the gap from 55→54 (S100a) or 56→55 (S100b). Even C ≤ 54 is a publishable-style partial
     result, though it would not meet this problem's "matching" target.
4. **Full optimality proof for a 100-mer.** Adapt Backofen–Will H-core enumeration to Z². To rule out C ≥ 49 for S100a,
   enumerate every 55-point H-set with ≥ 39 + 49 = 88 internal edges (the maximum is 95), then thread the chain
   with constraint propagation. For S100b, use 56 points with ≥ 90 edges (the maximum is 97). The certificate is the
   list of cores plus a threading-infeasibility certificate per core. It must re-check in ≤ 10 min, which is
   probably hard (my assessment).

## 8. Pitfalls

- **No `target` in the problem file.** Every certified PR ends `needs_review` (exit 3) and needs a maintainer. The
  `verify_note` fold checker does not exist as such in `tools/`.
- **Contacts vs bonds.** Count only |i − j| ≥ 2. Do not count H–H chain bonds; the edge bound subtracts them
  explicitly.
- **Reproduce the sequence exactly as written in the statement.** It equals the LMW RLE expansion; I checked all three.
- Moves must have length n − 1 and the walk must be injective. Absolute vs relative move encodings are a common
  source of errors.
- Some sources label the two 100-mers differently. S100a is "the first sequence of Ramakrishnan et al." (best −48);
  S100b is the second (−50). Shmygelska–Hoos number them 11 (−48) and 10 (−50) [R2].
- A fold equal to the record (C = 48/50) is not progress.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 8 of 8 confirmed. R1 PDF: −53/−48/−50, success 26%/2%/1%, "freely available for research purposes", ref. [13] König–Dandekar, [19] Ramakrishnan et al. R2 PDF + Crossref (venue now filled in: LNCS 2671, 400–417). R3 arXiv + PDF: E = −48 "several hundred times" at ca. 2.6 min, −50 hit 7 times and first found in their ref. [14] (Chikenji–Kikuchi–Iba, PRL), many −53 for N = 85. R4, R5 arXiv journal refs match (J. Stat. Phys. 144:638–651 (2011); PRL 102:178101 (2009)); R5 contains "ground states of sequence 2D100b are believed to…". R6 Crossref (BMC Bioinf. 9:230, 3D only in title). R7, R8 arXiv metadata match (R8 journal ref MLST 6, 035023).
- Corrections: R2 venue (previously flagged "from memory").
- Numeric claims spot-checked (own script on the problem-file strings): #H / H–H bonds = 55/39, 56/39, 59/49; min (r + c) with rc ≥ h = 15, 15, 16 (equal to ⌈2√h⌉); edge bounds 95/97/102 → C ≤ 56, 58, 53; PR #14's S85 move string has 84 moves, is self-avoiding and has exactly 53 H–H contacts. **S85 = −53 is therefore optimal**, confirming the dossier's key finding (the S85 "improve" target is impossible).
- Remaining unverified: R4 Table I details and R7's statement of the Harary–Harborth formula (the self-contained proof in §2 makes it unnecessary); §6 PR list (#14, #199 open; #156 closed) matches the PR dump.
