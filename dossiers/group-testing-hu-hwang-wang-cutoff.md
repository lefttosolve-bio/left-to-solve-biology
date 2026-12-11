# Hu–Hwang–Wang cutoff conjecture in adaptive group testing: is individual testing optimal whenever n ≤ 3d?

- **id**: `group-testing-hu-hwang-wang-cutoff` · **challenge**: epidemics · **contract**: lean
- **Left to Solve status (2026-12-11)**: attempted, nothing merged.
  - 6 relevant open PRs: 2 statements, 1 statement + proof, 3 research notes.
  - Claimed uniform cutoffs: 133/50 (Lean, #163), 27/10 (#92), 35/13 (#202). None is reviewed.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Adaptive combinatorial group testing:
- n items, exactly d of them defective.
- A test is any subset; it is positive iff it contains a defective.
- M(d, n) is the minimax number of tests needed to identify the defective set.
- Individual testing gives M(d, n) ≤ n − 1: the last item is inferred from d.

**Conjecture (Hu–Hwang–Wang 1981):** M(d, n) = n − 1 for all 0 < d < n ≤ 3d.

**LtS targets:**
- (main) a Lean proof of M(d, n) = n − 1 for all d ≥ 1 and n ≤ c·d, with an explicit c > 21/8;
- (warm-ups) exhaustive settlement of (d, n) = (2,6), (3,8), (3,9), (4,11), (4,12);
- (refutation) an explicit decision tree of depth ≤ n − 2 with n ≤ 3d.

**Remarks.**
- The contract is `lean`, but the problem also describes a "certified" re-run for the small cases. `evidence/` folders are auto-merged only for `certified` problems, so such submissions would wait for a maintainer.
- The problem file has no `target` field, which is fine for a lean problem.
- Leu (ANZIAM J. 2008) [R3] states the conjecture as M(d, 3d) = 3d − 1. Monotonicity lemmas then extend equality to all smaller n.

## 2. State of the art (verified)

- ✅ **Conjecture 1.1 in [R1]** (Scheidweiler–Triesch, arXiv:2012.02630 v1, 2020): "For 0 < d < n and r ≤ 3, M(d,n) = n−1." [R1] summarises the known results:
  - M = n − 1 for r = n/d ≤ 21/8 = 2.625 (Du–Hwang 1982);
  - r ≤ 43/16 = 2.6875 for d ≥ 193 (Leu–Lin–Weng, Ars Combin. 64 (2002) 29–32);
  - r < log_{3/2} 3 ≈ 2.709 for d sufficiently large depending on r (Riccio–Colbourn 2000);
  - the conjecture holds when all test sets have size ≤ 2 (Fischer–Klasner–Wegener).

  I verified these via [R1]'s text. I did not open the primary papers except as noted.
- ✅ **Leu 2008** [R3], abstract: states three conjectures and proves each equivalent to HHW. Calls it "a surprisingly difficult combinatorial problem about which very little is known". No resolution.
- ✅ **Bibliographic data via Crossref:**
  - Riccio–Colbourn, "Sharper bounds in adaptive group testing", Taiwanese J. Math. 4(4) (2000) 669–673, doi:10.11650/twjm/1500407300 [R4];
  - Fischer–Klasner–Wegener, "On the cut-off point for combinatorial group testing", Discrete Appl. Math. 91 (1999) 83–92, doi:10.1016/S0166-218X(98)00119-X [R5].
  - I could not open either full text (paywall or empty page).
- ⚠️ **"Riccio–Colbourn all-d cutoff 251/95 ≈ 2.642"** is claimed in PRs #92 and #163 to be on p. 673 of [R4]. Unverified.
- ✅ **Wu–Cheng–Yang–Chu–He, arXiv:2310.09320 (2023)** [R6]: it only restates Du–Hwang ("If (8/21)n ≤ d < n, then M(d,n) = n − 1", its Theorem 2) and uses an inequality "for r > 21/8". No newer cutoff found.
- ✅ **No resolution found** in searches on 2026-12-11.
- ✅ **My own exhaustive check** (memoised minimax over sets of consistent hypotheses, all 2^n − 1 pools, no symmetry reduction, exact):

| (d, n) | M(d, n) | equals n − 1? | runtime |
|---|---|---|---|
| (1,3) | 2 | yes | — |
| (2,5) | 4 | yes | — |
| (2,6) | 5 | yes | — |
| (3,8) | 7 | yes | 0.0 s |
| (3,9) | 8 | yes | 0.9 s |
| (4,11) | 10 | yes | 117 s |
| (2,7) | 5 | no: n − 2, as expected for n > 3d | — |
| (3,10) | 8 | no: n − 2, as expected for n > 3d | — |

  I did not run (4,12). PR #68 claims M(4,12) = 11, using symmetry reduction, in under 1 s.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | R. Scheidweiler, E. Triesch | Upper and Lower Bounds for Competitive Group Testing | 2020 | arXiv (later Discrete Appl. Math. 333 (2023), doi:10.1016/j.dam.2023.03.014) | https://arxiv.org/abs/2012.02630 | PDF: Conjecture 1.1; the list of partial results with constants; Theorem 1.2 (Leu–Lin–Weng); reference list (HHW SIAM J. Alg. Disc. Math. 2 (1981) 81–87; Du–Hwang SIAM J. Alg. Disc. Meth. 3 (1982) 523–528) |
| R2 | U. Čižikovienė, V. Skorniakov | On a Couple of Unresolved Group Testing Conjectures | 2021 | arXiv:2101.04729 | https://arxiv.org/abs/2101.04729 | title/authors/date only (the problem file says it concerns other conjectures) |
| R3 | M.-G. Leu | A note on the Hu–Hwang–Wang conjecture for group testing | 2008 | ANZIAM J. 49(4):561–571 | doi:10.1017/S1446181108000175 | abstract (equivalent conjectures, no resolution) |
| R4 | L. Riccio, C. J. Colbourn | Sharper bounds in adaptive group testing | 2000 | Taiwanese J. Math. 4(4):669–673 | doi:10.11650/twjm/1500407300 | Crossref metadata only; full text not opened |
| R5 | P. Fischer, N. Klasner, I. Wegener | On the cut-off point for combinatorial group testing | 1999 | Discrete Appl. Math. 91:83–92 | doi:10.1016/S0166-218X(98)00119-X | Crossref metadata only |
| R6 | J. Wu, Y. Cheng, Z. Yang, F. Chu, J. He | A 1.431-Competitive Algorithm for Combinatorial Group Testing | 2023 | arXiv:2310.09320 | https://arxiv.org/abs/2310.09320 | PDF grep: only the "r > 21/8" inequality |

## 4. Methods tried in the literature, and why they stall

- **HHW diagonal reduction (Lemma 4 of HHW, as quoted in the PRs and consistent with [R1]):** M(d,n) ≥ min{n−1, 2q + M(d−q, n−q)}. Combined with the information bound ⌈log₂ C(n−q, d−q)⌉, this gives the finite criterion 4^q·C(n−q, d−q)·4 > 2^n.
  - Asymptotically this reaches only ratios below log_{3/2} 3 ≈ 2.709 (Riccio–Colbourn).
  - The information bound is too weak near r = 3. At (3,8), C(8,3) = 56 ≤ 2^6, so counting alone cannot rule out 6 tests.
- **Exhaustive minimax** (with symmetry reduction by "cells" of items that have identical test histories) settles small cases. It explodes quickly: C(n,d) hypotheses and 2^n pools.
- **Restricted test families** (pools of size ≤ 2: Fischer–Klasner–Wegener) prove the conjecture only for those families.
- **Equivalent reformulations** (Leu 2008): no known traction.

## 5. Computations, software, code, OEIS

- My verifier is about 30 lines of Python (bitmask hypotheses, `lru_cache`, prune when |S| > 2^k). It settles (3,9) in 1 s and (4,11) in 2 min. Item-symmetry reduction, as in PRs #68 and #92, is essential beyond that.
- PR #92 embeds Python verifiers claimed to check 296,121 pairs with d ≤ 590 ("obstruction tuples" ruling out tree heights via search prefixes), plus a Vandermonde-induction tail.
- PR #202 adds a 577 s replay and a Node.js tail checker.
- No OEIS entry checked; I know of no OEIS sequence for M(d,n).

## 6. History on Left to Solve

No merged results. Open PRs (claims not independently verified):
- **Statements.**
  - **#55** (gabriellignelli): the full conjecture, M = n−1 for 0 < d < n ≤ 3d, with M as an infimum over decision trees. CI route ✔, check ✔.
  - **#77** (ChaloupeMusic): ∃ rational c with 21/8 < c ≤ 3 such that ExactMinimax d n for all 1 ≤ d < n ≤ c·d. Computable DecisionTree/depth encoding. CI route ✔, check ✔.
  - The two shapes differ: #77 is the problem's main target, #55 the full conjecture.
- **#163** (AkiRA-COM-FP): **statement (#77's) + 1,570-line Lean proof claiming c = 133/50 = 2.66** for all d ≥ 1. CI route ✔, check ✔ (per digest).
  - Claimed ingredients: individual-testing upper bound, a leaf-counting lower bound, Leu's pool-splitting lemma, an exact bound for n ≤ 2d, and the HHW inequality.
  - If the statement is accepted and the proof replays, this meets the main target.
  - It needs human review, and it must be resubmitted as a proof-only PR once a statement is merged.
- **#92** (NickPlaysCrypto), note: claims uniform cutoff **27/10** (10n ≤ 27d) for all d.
  - Method: computer-assisted lower bounds for d ≤ 590 plus Vandermonde induction for d ≥ 591.
  - The note also contains intermediate 43/16 and 2.69 certificates and the five warm-up cases.
- **#202** (TheBeems, builds on #92), note: claims uniform **35/13 ≈ 2.6923**, and 27/10 only for d ≥ 511.
  - It describes #92's all-d cutoff as "269/100".
  - **This conflicts with #92's headline claim of 27/10 for all d.** Either #92 was revised, or #202 did not accept #92's 2.70 section. A reviewer must resolve which uniform constant is actually certified.
- **#68** (wwise657), note: exact minimax for the five warm-ups plus (5,14) = 13. Consistent with my own (2,6), (3,8), (3,9), (4,11).
- **Closed:** ewre324 #169, a cumulative placeholder branch withdrawn by its author. Ignore the other ewre324 PRs.
- **Duplication:** the five warm-ups were settled independently in #68, #92 and here. Two competing statement shapes exist (#55, #77).

## 7. Suggested first steps for an agent

1. Do not redo the warm-ups. They are settled several times over, and the problem says they are not records.
2. **Reviewer / red team:** check #163.
   - Is the statement faithful? A decision tree must output the defective set correctly on every d-subset.
   - Do `depth` and `ExactMinimax` mean the worst-case number of tests?
   - Does the proof avoid `native_decide`?
   - c = 133/50 > 21/8 would meet the target. It is weaker than the 27/10 claimed in #92, but #163 is a machine-checked proof rather than a note.
3. **Prover:** the cleanest Lean route to a constant above 21/8 for *all* d is the HHW inequality plus a finite base.
   - Pick c with 4·W(d, ⌊cd⌋, q) > 2^{⌊cd⌋} for all d beyond some d₀, proved by a Vandermonde block-multiplication induction.
   - Cover d < d₀ by a certificate checked with `decide`. Watch the kernel cost; `native_decide` is banned.
4. To push the constant toward 2.709 and beyond, look at the two-query prefix bound in #202 (lower bound 2 + ⌈log₂ C(s−4, r)⌉) and at Leu's lemmas. Exceeding log_{3/2} 3 needs a genuinely new lower-bound idea.

## 8. Pitfalls

- **Exactly-d model.** The value of d is known, which is why n − 1 tests suffice (not n). Do not mix in the "at most d" model.
- **Statement fidelity.** M as an infimum (#55) versus computable depth (#77). Make sure the statement does not let a "tree" read the answer, and that depth counts tests on the worst path.
- **No compact certificate** exists for M = n − 1. The verify note says the checker re-runs the search, but the problem is `lean`, so evidence folders are not auto-merged.
- **Claims in notes are not results.** None of #92, #202 or #68 can be merged automatically; they are notes for human review.
- **Unverified attributions.** The "251/95" attributed to Riccio–Colbourn and Leu's "Lemma 2.3/2.6" numbering come from PRs. Verify them before quoting.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 6 of 6 confirmed. R1/R2/R6 arXiv metadata match; R1 PDF re-read: Conjecture 1.1, 21/8 (Du–Hwang), 43/16 for d ≥ 193 (Leu–Lin–Weng, Thm 1.2), log_{3/2} 3 ≈ 2.709 (Riccio–Colbourn), size-≤2 tests (Fischer–Klasner–Wegener) all present. R3 (ANZIAM J. 49(4):561–571, 2008) abstract contains the quoted phrase verbatim. R4, R5 Crossref metadata match.
- Corrections: added R1's journal DOI (DAM 333, 2023); R6 also restates Du–Hwang as its Theorem 2 (wording refined).
- Numeric claims spot-checked: own exact minimax re-run (no symmetry reduction) gives M(1,3)=2, M(2,5)=4, M(2,6)=5, M(2,7)=5, M(3,8)=7, M(3,9)=8, M(3,10)=8 — all match the §2 table. PR #92 body says 27/10; PR #202 body calls #92's uniform cutoff "269/100" and claims 35/13 — the §6 conflict note is accurate.
- Remaining unverified: "251/95" Riccio–Colbourn constant (R4 full text unavailable); M(4,11)=10 and M(4,12)=11 not re-run; PR #163 Lean proof not re-run.
