import Mathlib

/-!
# Random-Edge on AUSOs of the cube: expected fitter-mutant walk length

Formalisation of `random-edge-auso-semismooth-fitness-landscape`
(`problem.json`): let `O` be an acyclic unique sink orientation (AUSO) of
the `n`-cube `{0,1}^n` — equivalently a semismooth fitness landscape on `n`
biallelic loci. Random-Edge moves from the current vertex to a uniformly
random out-neighbour (a fitter one-mutant neighbour) and stops at the sink.
Write `E(n)` for the maximum, over all AUSOs `O` of the `n`-cube and all
starting vertices `v`, of the expected number of steps to reach the sink.
Known bounds are `2^{Ω(√(n log n))} ≤ E(n) ≤ O(1.8^n)`, and the problem asks
to improve either bound. This statement offers both alternatives of the
problem's `verify_note`, as a disjunction:

* **(i) Lower branch.** There exist `c > 0` and `α > 1/2` such that,
  eventually in `n` (for all sufficiently large `n`), some AUSO and some
  starting vertex have expected Random-Edge hitting time at least
  `2^{c·n^α}` (real power). This is the `∀ᶠ`-in-`n` reading of an asymptotic
  lower bound `> 2^{c·n^α}` with `α > 1/2`; note `2^{Ω(√(n log n))}` alone
  yields no fixed `α > 1/2`, so this branch asserts a genuine improvement.
* **(ii) Upper branch.** There exists a real `c` with `1 < c < 9/5` such that
  for every `n`, every AUSO `O`, and every starting vertex `v`, the expected
  hitting time is at most `c^n`. Here `9/5` is the exact rational for the
  `1.8` of the verify note, the inequality `c < 9/5` is strict as required,
  and the bound is stated for all `n` with no hidden `O(·)` prefactor —
  stronger than the known `O(1.8^n)`, and the literal reading of
  `E(n) ≤ c^n` with `c < 1.8`. The range `1 < c` excludes the vacuous-looking
  `0 ≤ c` (borrowed-and-corrected from community PR #91, see below): for
  `n ≥ 1` some AUSO start needs `≥ 1` expected steps, so no `c ≤ 1` could
  work, and `c = 1` would falsely assert `E(n) ≤ 1`.

## Encoding choices (and credit)

This candidate keeps the bundled AUSO structure of PR #12 and borrows from
community PR #91 (`community91.lean`) the phrasing — not the code — of its
three Prop conditions: antisymmetry `O (flipAt v i) i = !(O v i)` (each
undirected edge oriented exactly one way), the face-sink condition (a vertex
of the face with no out-edge inside the face), and acyclicity witnessed by a
rank strictly increasing along out-edges. PR #91 packages these as Props
with a rank-dependent fuel `sup ρ` and defines `E(n)` by a double `sSup`
over ranks and AUSOs; we instead bundle the rank (bounded by `2^n`, see
below) into the structure and use the fixed fuel `2^n`, so `E(n)` itself is
never defined and no `sSup` junk values (`sSup ∅ = 0` in `ℝ`) can arise:
the upper branch is the equivalent pointwise `∀ O v, expSteps O v ≤ c^n`
form of `E(n) ≤ c^n`, and the lower branch is `∃ O v, 2^{c·n^α} ≤ expSteps O v`.
(AUSOs do exist for every `n` — e.g. orient every edge toward the all-`true`
corner, rank = Hamming weight — so the `∀ O` upper branch is not vacuous;
exhibiting one is a proof-phase lemma, not part of this statement.)

Faces are encoded PR-#12-style by a partial assignment
`p : Fin n → Option Bool` (`none` = free coordinate, `some b` = fixed to
`b`), which has exactly one representation per face, rather than PR-#91's
free-set-plus-total-assignment encoding with its redundant values.

## Expected steps, fuel, and the `n = 0` edge case

`expAux O k v` unfolds the Random-Edge recursion `E[v] = 0` at a sink and
`E[v] = 1 + average of E[·] over out-neighbours` otherwise, with `k` counting
unfoldings (`0` at fuel `0`, unreachable on a live walk — next paragraph).
`expSteps O v := expAux O (2^n) v`. The fuel `2^n` is adequate *because of*
the bundled rank: `rank_mono` strictly increases the natural-valued rank
along every out-edge and `rank_lt` bounds it by `2^n`, so every directed
path has length at most the rank range, i.e. `≤ 2^n - 1 < 2^n`, and the
recursion never truncates a walk that has not yet reached the sink.
(Fuel `1` already gives the correct value `1` for a vertex whose only
out-neighbour is the sink, so there is no off-by-one risk at the boundary.)

Edge case `n = 0`: the cube is a singleton, `2^0 = 1`, `rank_lt` forces
`rank = 0`, the unique vertex is the global sink, `outIdx` is empty, and
`expSteps = 0`. The upper bound at `n = 0` reads `0 ≤ c^0 = 1`, which holds
for every real `c` and imposes no constraint; the lower branch is
eventual in `n` and unaffected. No special-casing is needed, but the
conventions above are recorded here so that a proof phase need not
rediscover them.
-/

namespace Bio

namespace RandomEdgeAUSO

/-- A vertex of the `n`-cube `{0,1}^n`. -/
abbrev Cube (n : ℕ) := Fin n → Bool

/-- Flip coordinate `i` of a vertex (api: PR #91's `flipv`, renamed per PR #12). -/
def flipAt {n : ℕ} (v : Cube n) (i : Fin n) : Cube n :=
  Function.update v i (!(v i))

/-- `v` is a sink of the face given by the partial assignment `p`
(`none` = free, `some b` = fixed to `b`): it agrees with every fixed
coordinate and has no out-edge at any free coordinate. -/
def IsSinkIn {n : ℕ} (orient : Cube n → Fin n → Bool) (p : Fin n → Option Bool) (v : Cube n) : Prop :=
  (∀ i b, p i = some b → v i = b) ∧ (∀ i, p i = none → orient v i = false)

/-- An acyclic unique sink orientation of the `n`-cube, bundled:
antisymmetry on every edge, a rank strictly increasing along out-edges and
bounded by `2^n` (no loss of generality on the finite cube: any acyclic
orientation admits such a rank, e.g. longest directed path ending at `v`),
and a unique sink in every face. -/
structure AUSO (n : ℕ) where
  orient : Cube n → Fin n → Bool
  consistent : ∀ v i, orient (flipAt v i) i = !(orient v i)
  rank : Cube n → ℕ
  rank_lt : ∀ v, rank v < 2 ^ n
  rank_mono : ∀ v i, orient v i = true → rank v < rank (flipAt v i)
  face_unique_sink : ∀ p : Fin n → Option Bool, ∃! v, IsSinkIn orient p v

/-- Out-neighbour coordinates of `v`: the indices `i` with an out-edge
`v → flipAt v i`. Distinct indices give distinct neighbours, so averaging
over this finset is the uniform Random-Edge choice. -/
def outIdx {n : ℕ} (O : AUSO n) (v : Cube n) : Finset (Fin n) :=
  Finset.univ.filter (fun i => O.orient v i = true)

/-- Fuel recursion for the expected hitting time: `0` at fuel `0` or at a
sink (no out-neighbours), else `1 +` the average over out-neighbours. -/
noncomputable def expAux {n : ℕ} (O : AUSO n) : ℕ → Cube n → ℝ
  | 0, _ => 0
  | k + 1, v =>
      if (outIdx O v).card = 0 then 0
      else 1 + (∑ i ∈ outIdx O v, expAux O k (flipAt v i)) / ((outIdx O v).card : ℝ)

/-- Expected Random-Edge steps from `v` to the sink of `O`, with fuel `2^n`;
adequate by `rank_lt` + `rank_mono` (see module doc). -/
noncomputable def expSteps {n : ℕ} (O : AUSO n) (v : Cube n) : ℝ :=
  expAux O (2 ^ n) v

end RandomEdgeAUSO

/-- The problem statement: lower branch (i) `∃ c α, 0 < c ∧ 1/2 < α` with
eventually in `n` an AUSO start of expected length `≥ 2^{c·n^α}`, **or**
upper branch (ii) `∃ c, 1 < c < 9/5` with every AUSO start of expected
length `≤ c^n` for all `n`. -/
theorem random_edge_auso_semismooth_fitness_landscape.statement :
    (∃ c α : ℝ, 0 < c ∧ 1 / 2 < α ∧ ∀ᶠ n : ℕ in Filter.atTop,
      ∃ O : RandomEdgeAUSO.AUSO n, ∃ v : RandomEdgeAUSO.Cube n,
        (2 : ℝ) ^ (c * (n : ℝ) ^ α) ≤ RandomEdgeAUSO.expSteps O v) ∨
    (∃ c : ℝ, 1 < c ∧ c < 9 / 5 ∧ ∀ n : ℕ, ∀ O : RandomEdgeAUSO.AUSO n,
      ∀ v : RandomEdgeAUSO.Cube n, RandomEdgeAUSO.expSteps O v ≤ c ^ n) := by
  sorry

end Bio
