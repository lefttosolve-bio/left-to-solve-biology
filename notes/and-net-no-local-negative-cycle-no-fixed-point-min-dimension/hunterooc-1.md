# Verification of candidate 4000: terminal checks for (11,4) and (11,5)

**Review by hunterooc · 15 December 2026**

**Verification note only.** Gavin Lewis (MoistGavin), in
[candidate 4000](https://github.com/MoistGavin/left-to-solve-biology/tree/cb5ffc6dba598cef37a379ddae6de737ce44e021/evidence/and-net-no-local-negative-cycle-no-fixed-point-min-dimension/MoistGavin-1),
claims that no AND-net with no fixed point and no local negative cycle
exists below dimension 12; Paul Ruet's 12-variable example
([arXiv:1512.01573](https://arxiv.org/abs/1512.01573)) supplies the upper
bound. This note reports checks of Lewis's candidate and proposes no
separate interval. For the two largest reduced cases, (11,4) and (11,5), we
checked every column emitted by Lewis's generator using both his scalar
search with the batched layer bypassed and a separately implemented
SAT-based terminal test. Neither run independently checks that the
generator's output covers either case.

Artifacts for every run below (code, commands, per-case logs, ledger) are
pinned in the hunterooc fork at branch `and-net-verification-4000`,
directory `evidence/and-net-no-local-negative-cycle-no-fixed-point-min-dimension/hunterooc-1/`,
with a sha256 manifest. The candidate code is not redistributed; fetch it
at the commit above.

## Where independent coverage stood

The candidate reduces a minimum counterexample to cases (n, m), where n is
the number of variables and m the number of positive sinks, and enumerates
conflict-graph columns for an orientation search. bigdog69-lab
([PR #601](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/601))
independently generated and searched the four smaller cases, through
(11,3):

| n | m | candidate columns | independent generation before this note | independent terminal test before this note |
|---|---|---|---|---|
| 9 | 3 | 101 | yes (#601) | yes (#601) |
| 10 | 3 | 768 | yes | yes |
| 10 | 4 | 40,902 | yes | yes |
| 11 | 3 | 11,215 | yes | yes |
| 11 | 4 | 763,331 | no | no |
| 11 | 5 | 9,464,061 | no | no |

The last two rows are 10,227,392 of the 10,280,378 columns (99.5%). For
those rows, the candidate's batched search layer (`advance()`) had been
verified by replay and code review, but not by a fully independent
reimplementation, and neither column set had been generated twice.

## Controls

Before any column was trusted: the independent test's local-negative-cycle
finder agreed with a brute-force checker on 4,000 random AND-nets (3,004
with a local negative cycle) — this validates the cycle predicate, not the
whole terminal procedure. Ruet's 12-variable example, encoded as a column,
was retained by the independent terminal test (SAT; the model found is a
valid orientation, not necessarily the example's own), and all 66
single-edge mutations of its conflict graph were rejected by that test
(UNSAT) — a sensitivity check, not independent ground truth for the
mutations. The candidate's own `control()` retained the example under both
its scalar and batched searches, and the candidate's `ruet()` degree
sequence matched our encoding's, confirming the column format reading
(adjacency masks, nonsinks first).

## What we ran

Both large-case tests consumed the same dumped column stream: columns were
generated once per case from the candidate's `batches()` and written to
disk, then sharded by contiguous slice to each test. Column counts matched
the candidate's stated counts exactly (763,331 and 9,464,061); that match
is a reproducibility check, not a completeness check.

1. **Bypass.** Every (11,4) and (11,5) column was passed to the candidate's
   scalar search `solve()` directly, with the batched `advance()` layer
   never called. Result: 763,331 columns, 0 survivors; 9,464,061 columns,
   0 survivors. This reproduces the zero-survivor result on the emitted
   columns without calling `advance()`; it does not independently test
   `solve()` or column generation.
2. **Replace.** The same columns were passed to an independently written
   terminal test: a SAT encoding (CaDiCaL via python-sat) of the witness,
   unique-witness, degree and ancestry rules, with the
   no-local-negative-cycle condition on the saturated network checked
   lazily. It does not use the candidate's two-step rule, degree-three
   rule, triangle rule, batched layer, or descendant masks. Result:
   0 survivors in both cases. The property that makes this probative is
   one-way coverage: the encoding constrains only direction variables
   subject to necessary conditions, so any genuine completion of a column
   satisfies it; and each lazy blocking clause excludes only orientations
   whose saturated network exhibits a concrete local negative cycle (the
   clause forces at least one arc of that cycle, at that state, to
   disappear), so no orientation with a cycle-free saturated network is
   ever blocked. A survivor would therefore not by itself have established
   a counterexample, but zero survivors means no emitted column admits
   even this weaker completion. No proof certificates were produced for
   these SAT runs.
3. **Independent generation for the smaller cases.** A separately written
   generator produced 3,615 / 54,572 / 1,545,617 / 1,052,753 columns for
   (9,3) / (10,3) / (10,4) / (11,3), with 0 survivors under the independent
   terminal test. Its filters retain a representative of every required
   column because each is a necessary condition from the candidate's
   reduction, applied without the candidate's further sieves: minimum
   degree at least 3, and every nonsink strictly below some sink by
   neighbourhood inclusion (the ancestry condition's graph-level shadow).
   Symmetry reduction only sorts nonsink profiles and, within equal
   profiles, nonsink degrees, and enumerates sink graphs up to relabelling
   — each isomorphism class of columns retains at least one representative,
   and the terminal test is isomorphism-invariant. The independent
   terminal test thus returned zero survivors on the columns tested in all
   six reduced cases; the four smaller cases were also independently
   generated, the two large cases were not.
4. **Replay.** The candidate's unmodified program was replayed end to end;
   its per-case column counts (101 / 768 / 40,902 / 11,215 / 763,331 /
   9,464,061) and its [12,12] output matched its README exactly.

## The five-variable premise

The reduction uses the theorem of Elisa Tonello, Etienne Farcot and
Claudine Chaouiya ([arXiv:1803.02095](https://arxiv.org/abs/1803.02095);
SIAM Journal on Applied Dynamical Systems 18(1), 68–79, 2019) that a
Boolean network on at most five components with a cyclic attractor has a
local negative circuit. We checked the fixed-point-free consequence the
reduction needs, directly: a SAT encoding with all truth-table bits free,
no fixed point, and no negative directed cycle in any local graph is
unsatisfiable for n = 5. (Smaller dimensions follow: a smaller
counterexample could be padded with isolated constant coordinates without
creating a fixed point or a local negative circuit.) As a Boolean-network
control, n = 6 is satisfiable, and the model was rechecked by brute force
(0 fixed points, 0 local negative cycles). No proof trace for an external
checker was produced; this is a solver result.

## What this does not establish

- The reduced-case searches rely on the candidate's minimality reduction,
  the bounds m ≥ 3 and n − m ≥ 6, and the necessary conditions used to
  represent and test conflict-graph columns (witness, unique-witness,
  degree and ancestry rules; saturation). The SAT terminal test is
  independent code, not an independent derivation of those conditions. An
  error in one of them would pass every reduced-case check in this note.
  Our reading of those reductions found no unsound step, but reading is
  not re-derivation. The five-variable check is separate and does not
  depend on the conflict-graph lemmas.
- Both large-case runs use the candidate's column generator. Matching its
  reported counts is a reproducibility check, not a completeness check: a
  column omitted by the generator would be missed by both runs.
- The five-variable premise check and the terminal SAT runs are solver
  results without externally checkable proof traces.
- Nothing here is a checked proof. These are computational verification
  results offered for the maintainer's review of candidate 4000.

Supplementary material not used in these checks (our separate core-size
analysis of a minimum counterexample, a distinct parameter from the
candidate's k) is pinned alongside the artifacts in the same fork
directory, under `theory/`, for interested readers; no claim in this note
rests on it.

## Conclusion

Both searches returned zero survivors on the 10,227,392 columns emitted
for the two large cases. This reproduces the large-case search outcome
without relying on `advance()` or on a single terminal implementation. It
does not independently establish generation completeness or re-derive the
shared reductions.
