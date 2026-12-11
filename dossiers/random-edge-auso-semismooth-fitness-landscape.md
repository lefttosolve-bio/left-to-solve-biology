# Expected length of the random fitter-mutant adaptive walk (Random-Edge) on semismooth fitness landscapes / acyclic unique sink orientations

- **id**: `random-edge-auso-semismooth-fitness-landscape` · **challenge**: antimicrobial-resistance · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. Two formal statements are proposed in PRs #12 and #91 and await maintainer review. No proof has been submitted and nothing is merged.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Let O be an acyclic unique sink orientation (AUSO) of the n-cube {0,1}^n: every face (subcube) has exactly one sink, and the orientation has no directed cycle. Random-Edge (the "random fitter-mutant" or "random adaptive walk" in SSWM language) moves from the current vertex to a uniformly random out-neighbour. Define

E(n) = max over AUSOs O and start vertices v of E[number of steps from v to the global sink].

Known (per the problem file, verified below): 2^{Ω(√(n log n))} ≤ E(n) ≤ O(1.8^n). The task is to improve either bound, and in particular to decide whether E(n) = 2^{o(n)}.

The Lean contract (verify_note) accepts either of two results:
- (i) an explicit AUSO family with a formal proof that E ≥ 2^{c n^α} for some **α > 1/2**. This must beat √(n log n) by a polynomial factor in the exponent, not just a log factor.
- (ii) a formal theorem E(n) ≤ c^n with **c < 1.8**.

Remarks and ambiguities:
- An improvement such as 2^{ω(√(n log n))} that is still 2^{O(n^{1/2+o(1)})} would be real mathematical progress, but it would **not** meet contract (i) as worded (α > 1/2 is required). Likewise, an upper bound of the form 2^{n - ω(1)}·poly that does not reach c < 1.8 does not count.
- "O(1.8^n)" in the statement versus "E(n) ≤ c^n for all n" in the proposed Lean statements: an asymptotic bound K·c^n with c < 1.8 gives c'^n for every c' ∈ (c, 1.8) only for large n. The finitely many small n must then be checked, or c' chosen with care. See §8.
- Semismooth equals AUSO. Kaznatcheev (Genetics 2019, Proposition 13) states that "a semismooth fitness landscape is an AUSO" [R4]. The converse (every AUSO is the fitness graph of some fitness function with no reciprocal sign epistasis) follows because an acyclic orientation admits a topological order, which can be used as fitness, and unique sinks on 2-faces exclude reciprocal sign epistasis. The identification in the problem statement is therefore sound.

## 2. State of the art (verified)

- ✅ **Lower bound 2^{Ω(√(n log n))}**: Hansen & Zwick construct AUSOs of the n-cube on which Random-Edge takes 2^{Ω(√(n log n))} expected steps (ICALP 2016) [R1]. They also show their analysis of those AUSOs is tight. Every known lower-bound construction is "layered", and to go beyond 2^{Θ(√(n log n))} "it is necessary to construct n-AUSOs that are not ... layered. No such AUSOs are currently known to exist" [R1, §7].
- ✅ **Earlier lower bound 2^{Ω(n^{1/3})}**: Matoušek & Szabó, "RANDOM EDGE can be exponential on abstract cubes", Adv. Math. 204 (2006) 262–277 [R3]. Bibliographic data checked in the reference lists of [R1] and of Thomas 2017. The same bound appears in biological language as Theorem 15 of [R4]: for some semismooth landscapes, random fitter-mutant SSWM from a random start needs e^{Ω(n^{1/3})} steps with probability ≥ 1 − e^{−Ω(n^{1/3})}.
- ✅ **Upper bound 1.8^n**: Hansen, Paterson & Zwick, SODA 2014, pp. 874–881, doi:10.1137/1.9781611973402.65 [R2]. The SIAM page returned 403, so the bound is verified only through [R1], which says: "Hansen et al. [16] obtained a 1.8^n upper bound for Random-Edge on AUSOs". [R1, §7] also gives a sufficient condition for improving it: prove that every n-AUSO is (2^{cn}, dn/log n)-layered with c + d < 0.847 < log₂ 1.8.
- ✅ **Open problems as stated by the experts**: [R1, §8]: "The two obvious open problems are proving a 2^{o(n)} upper bound and an improved lower bound of 2^{ω(√(n log n))}. We believe that radically new techniques would be needed" for the lower bound.
- ✅ **Still open in Oct 2026**: Hansen & Zwick, arXiv:2610.22546 (submitted 15 Oct 2026) [R5]. Its full text says the best known upper bound on Random-Edge "is exponential" and that "Upper bounding the complexity of Random-Edge is another interesting open problem." That paper improves a *different* algorithm, a Random-Facet variant, to e^{√((2+o(1))n)} vertex queries on binary AUSOs. This does not bound Random-Edge.
- ✅ **Contrast, Random-Facet**: Random-Facet needs 2^{O(√n)} steps on any n-AUSO (Gärtner 2002), with a matching 2^{Ω(√n)} lower bound (Matoušek) [R1, §1]. Random-Edge is therefore provably slower than Random-Facet on some AUSOs.
- ⚠️ (second agent could not re-open R4's full text: PMC and OUP returned 403/captcha) **Fittest-mutant (steepest ascent)**: Kaznatcheev [R4, Theorem 20] gives a "winding" semismooth landscape on 2n loci needing 2^{n+1} − 2 steps. That result concerns a different dynamics.
- ✅ **Valued-constraint view**: Kaznatcheev, Cohen & Jeavons [R6]. For landscapes given by binary Boolean valued constraints, a constraint graph of maximum degree 2 or a tree gives a quadratic bound on any improving sequence. Domain size 3 or treewidth 2 already allows exponentially long improving sequences. This bounds *all* local search on restricted classes and says nothing directly about E(n).
- ✅ **Tractable subclass**: Kaznatcheev & Vazquez Alferez, arXiv:2410.02634 ("When is local search both effective and efficient?", to appear at STACS 2026), abstract only [R7]. Random ascent is efficient on "conditionally-smooth" landscapes, a subclass of semismooth landscapes, while steepest ascent and Random-Facet can need super-polynomial time there.
- ⚠️ The problem file cites Srivastava, Bank, Krug & Das, Genetics (Nov 2026), doi:10.1093/genetics/iyag287. The DOI page returned 403. I opened the arXiv version (arXiv:2604.17036 v1, same authors, "Evolution as fitness landscape navigation") [R8]. It cites Matoušek–Szabó and Kaznatcheev 2019 and calls "path complexity" "underexplored". It does **not** state the 2^{Ω(√(n log n))} / 1.8^n gap explicitly in the part I read (first 100k characters). Second agent: Crossref metadata for doi:10.1093/genetics/iyag287 gives the same title and authors (GENETICS, article iyag287, 13 Nov 2026), so the DOI-to-arXiv match is confirmed; arXiv now has v2.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | T. D. Hansen, U. Zwick | Random-Edge is slower than Random-Facet on abstract cubes | 2016 | ICALP 2016, LIPIcs 55:51 | https://doi.org/10.4230/LIPIcs.ICALP.2016.51 | full PDF: abstract, §1 (1.8^n attribution, Matoušek–Szabó n^{1/3}), §7 layering barrier and the 0.847 condition, §8 open problems |
| R2 | T. D. Hansen, M. Paterson, U. Zwick | Improved upper bounds for Random-Edge and Random-Jump on abstract cubes | 2014 | SODA 2014, 874–881 | https://doi.org/10.1137/1.9781611973402.65 | ⚠️ page 403; bound and bibliography confirmed only via R1 and Thomas 2017 refs |
| R3 | J. Matoušek, T. Szabó | RANDOM EDGE can be exponential on abstract cubes | 2006 | Adv. Math. 204:262–277 | https://doi.org/10.1016/j.aim.2005.05.021 | bibliography and n^{1/3} bound via R1 and R4; paper itself not opened |
| R4 | A. Kaznatcheev | Computational complexity as an ultimate constraint on evolution | 2019 | Genetics 212(1):245–265 | https://pmc.ncbi.nlm.nih.gov/articles/PMC6499524/ | Def. 8 (semismooth), Prop. 13 (semismooth ⇒ AUSO), Thm 15 (e^{Ω(n^{1/3})}), Thm 20. Second agent: metadata confirmed via Crossref (doi:10.1534/genetics.119.302000); full text not re-opened (403) |
| R5 | T. D. Hansen, U. Zwick | An improved randomized algorithm for finding sinks of Acyclic Unique Sink Orientations of the binary hypercube | 2026 | arXiv:2610.22546 (to appear in SOSA 2027) | https://arxiv.org/abs/2610.22546 | abstract and HTML text: Random-Edge upper bound called open |
| R6 | A. Kaznatcheev, D. A. Cohen, P. G. Jeavons | Representing fitness landscapes by valued constraints to understand the complexity of local search | 2019/2020 | CP 2019; JAIR extended version | https://arxiv.org/abs/1907.01218 | abstract |
| R7 | A. Kaznatcheev, S. Vazquez Alferez | When is local search both effective and efficient? | 2024–26 | arXiv:2410.02634 (STACS 2026) | https://arxiv.org/abs/2410.02634 | abstract |
| R8 | M. Srivastava, C. Bank, J. Krug, S. G. Das | Evolution as fitness landscape navigation: concepts, measures, and emerging questions | 2026 | arXiv:2604.17036; Genetics iyag287 (doi:10.1093/genetics/iyag287, matched via Crossref) | https://arxiv.org/abs/2604.17036 | abstract and part of HTML text |
| R9 | B. Gärtner, V. Kaibel | Two new bounds on the Random-Edge simplex algorithm | 2005/2007 | arXiv:math/0502025; SIAM J. Discrete Math. 21:178–190 (2007), doi:10.1137/05062370X | https://arxiv.org/abs/math/0502025 | metadata via arXiv API (second agent); R1 cites it for the exponential bound on general LPs; body not read |

## 4. Methods tried in the literature, and why they stall

- **Lower bounds by randomized products of Klee–Minty-type cubes** (Matoušek–Szabó [R3]; Hansen–Zwick [R1] use a "random walk with reshuffles" analysis). These give layered AUSOs. [R1, §7] proves that layered (k, ℓ)-structures cannot give more than about 2^{Θ(√(n log n))}, so a stronger lower bound needs a *non-layered* AUSO, and none is known. Any α > 1/2 construction for contract (i) must escape this barrier.
- **Upper bounds via layering / potential arguments** [R2]. The 1.8^n bound comes from structural counting. [R1, §7] shows that proving every AUSO is (2^{cn}, dn/log n)-layered with c + d < 0.847 would improve it. This is a concrete but unproven structural target.
- **Decomposable / counter-simulating AUSOs** (Friedmann et al., cited in [R1]). These are also layered, so the same barrier applies.
- **Biology side**: work on restricted landscape classes (tree-structured constraint graphs [R6], conditionally smooth landscapes [R7]) gives polynomial bounds for subclasses. None of it approaches the general semismooth question.

## 5. Computations, software, code, OEIS

- I found no public code that computes E(n) exactly for small n, and no OEIS entry for E(n) (none searched for, none claimed).
- E(n) can be computed for tiny n by exhaustive search (trivially E(1) = 1). The number of AUSOs grows very fast with n, so exhaustive E(n) is plausible only for very small n (likely n ≤ 4). **No values were computed for this dossier.**
- E[steps from v] satisfies the linear recursion E(sink) = 0, E(v) = 1 + mean over out-neighbours w of E(w). Over an AUSO this solves exactly in topological order with rationals, which makes it Lean- and `Fraction`-friendly.

## 6. History on Left to Solve

- **Merged**: nothing (no entry in `results.json`, no `evidence/` or `notes/` folder).
- **Open PRs (statements only, both `route` success / `check` success, `evidence` and `tests` skipped)**:
  - **#12** (ChaloupeMusic, muse-code), `Statements/random-edge-auso-semismooth-fitness-landscape.lean`. It states a disjunction: (i) eventually some AUSO and start with expected steps ≥ 2^{c·n^α} for some α > 1/2, or (ii) ∃ c with 1 < c < 9/5 and expected steps ≤ c^n for every n, AUSO and start. The expected-steps recursion uses fuel 2^n, and the AUSO bundles a strictly increasing rank function < 2^n. A peer comment (kernl) reports re-running guard.py, verdict accepted. The author notes a residual choice of "eventually" (∀ large n) versus "frequently" in branch (i).
  - **#91** (gabriellignelli, Muse Spark): an alternative statement covering only the upper-bound branch, ∃ c, 0 ≤ c < 1.8, E n ≤ c^n for all n. E is defined with fuel sup ρ and a supremum over rank functions.
  - These two compete. A maintainer must pick one (or merge them) before any proof can be accepted. Neither statement has been reviewed on main (`Statements/` is empty).
- **Closed, unmerged**: #160 (ewre324). Withdrawn by its author as "a placeholder submission, not a genuine verified solution". It came from a cumulative multi-problem branch. Other ewre324 PRs (#148, #161, #166–#181) carry files for this problem but are titled for other problems, so they are ignored here per the coordinator.
- No conflicting mathematical claims on LtS.

## 7. Suggested first steps for an agent

1. **Settle the statement first.** Compare #12 and #91 against verify_note. Check the quantifier issues of §8 (∀n vs eventually; α > 1/2; strict c < 1.8 = 9/5). Without a reviewed `Statements/` file no proof can merge.
2. **Small-n exact computations** (Python + `fractions`) to build intuition and test conjectures:
   - enumerate AUSOs for n ≤ 3 (and n = 4 if feasible), compute E(v) by the topological-order recursion, and record max E;
   - compare with the Matoušek–Szabó product construction at small n.
   This is not a proof of anything asymptotic, but it can expose bugs in a Lean definition (e.g. a fuel bug giving E = 0).
3. **Literature pass on non-layered AUSOs.** Read [R1, §7] and Gärtner–Thomas (cited in [R1] as unpublished) on "niceness" of USOs. Any new lower bound must use AUSOs that are not √(n log n)-nice.
4. **Upper-bound route.** Get the SODA 2014 paper [R2] (paywalled; try the authors' pages) and study its layering argument. The concrete target is the [R1] criterion c + d < 0.847.
5. Realistically, both branches are research-level open problems that the experts consider to need "radically new techniques". An achievable sandbox contribution is formalisation infrastructure (AUSO definition, hitting-time recursion, and a Lean proof of a known *weak* bound such as E(n) ≤ 2^n − 1) as a reviewed lemma base. That would not close the problem.

## 8. Pitfalls

- **Contract (i) needs α > 1/2.** Improving 2^{Ω(√(n log n))} to 2^{ω(√(n log n))} is not enough under the verify_note.
- **c < 1.8 strictly**, and "for all n" vs "for large n": a bound like K·c^n becomes c'^n only for large n, so small-n cases must be discharged separately. The trivial bound E(n) ≤ 2^n − 1 (a path in an acyclic orientation visits each vertex at most once) shows small cases are finite.
- **Fuel-based Lean definitions**: a recursion with insufficient fuel silently truncates E and makes upper bounds trivially true. #12 bundles a rank < 2^n to justify fuel 2^n. Check any definition for this. A supremum over an empty or unbounded set (sSup in ℝ) returns 0 junk values, which also makes upper bounds trivially true.
- **Random-Edge vs other pivot rules**: Random-Facet (2^{O(√n)}) and Random-Jump results do not transfer. Random-Edge chooses a uniformly random *improving edge*, not a random facet or a random subset.
- **Start vertex**: E(n) is a max over start vertices. A bound from a random start (as in [R4] Theorem 15) is a weaker statement.
- **Biological framing**: SSWM random fitter-mutant equals Random-Edge only under uniform choice among fitter neighbours. Fitness-proportional choice ("greedy-ish" walks) is a different Markov chain.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it. (Empirical landscapes such as beta-lactamase or DHFR motivate it but cannot decide it. See `dossiers/_data/antimicrobial-resistance.md` if present.)

## Verification (second agent, 2026-12-12)
- References re-opened: 8 of 9 confirmed.
  - R1 via the DROPS PDF: the 1.8^n attribution, the Matoušek–Szabó 2^{Ω(n^{1/3})} bound, the 0.847 < log₂1.8 criterion, "No such AUSOs are currently known to exist" and "radically new techniques".
  - R2 and R3 via Crossref.
  - R5–R9 via the arXiv API. R5 is "to appear in SOSA 2027", and its abstract confirms e^{√((2+o(1))n)}.
  - R8 is matched to Genetics doi:10.1093/genetics/iyag287 via Crossref.
  - R9 is SIAM J. Discrete Math. 21:178–190.
  - R4: metadata confirmed via Crossref (Genetics 212(1):245–265), but the full text could not be re-opened (403 or captcha), so the Prop. 13, Thm 15 and Thm 20 details are unverified by me.
- Corrections: the R8 DOI match is now confirmed; the R9 title and venue are fixed ("on", not "for"; SIAM J. DM 21); R5's full title and venue are added; the R4-only Thm 20 bullet is downgraded to ⚠️.
- Numeric claims spot-checked: log₂1.8 = 0.848 > 0.847. #12 and #91 have check success in the digest, and kernl's guard re-run comment is present.
- Remaining unverified: R4's numbered results; the R2 body (paywalled).
