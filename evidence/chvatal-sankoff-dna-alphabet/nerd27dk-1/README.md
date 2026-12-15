# A slot-weighted fractional-backtracking cover for four-letter LCS, computed at 0.667407589975

For independent uniform words of length `n` over the four-letter DNA alphabet, let `L_n` be the
length of their longest common subsequence and `γ₄ = lim E[L_n]/n`.

## Status

This directory holds a **weighted-automaton computation, not a certificate of a bound**. Three
statements, in increasing order of what they claim.

* `run.py` builds a cover of the canonical backtracking paths over pairs of words and checks, in
  exact integer and rational arithmetic, that the cover's **slot-weighted** transition matrix has
  spectral radius below 1 at the ten prices printed in `main()`.
* At those prices the same exact arithmetic verifies the rational inequality `B < 267/400`, where
  `B = 0.667407589975` is the Jensen threshold of the two independent words (below).
* The step from that slot-weighted matrix to the product indexed by the two fixed input words — the
  quantity the Jensen argument averages — is **not proved here**. The section "The step that is not
  proved" exhibits a reachable history where the two readings differ, so these materials do not
  establish a bound on `γ₄`.

`claim.json` holds `{"interval": ["0", "267/400"]}`, the line the program prints. The left endpoint
is trivial; the right endpoint is the value the program's own arithmetic supports on the
slot-weighted matrix, subject to the unproved step above.

## What is computed

The program is the one of #412 (folder `mrcoven94-1`) with a single change: the five four-letter
pattern costs are no longer shared between the two words. In #412 an `X`-step and a `Y`-step of the
same equality pattern carried the same price, which forces the price vector to be symmetric even
though the canonical rule is not — on a tie it prefers the `Y`-deletion, so an `X`-step carries a
drop gate that a `Y`-step does not. The step classes are therefore

| slot | full price | half price (genuine tie) |
| --- | --- | --- |
| `X`-steps | classes `0..4` | classes `15..19`, price halved |
| `Y`-steps | classes `5..9` | classes `20..24`, price halved |
| matches | class `30 + 5u + v`, price `α cˣ_u cʸ_v` | — |
| absent slot | class `255` | — |

The five classes, in the program's order, are the equality patterns of the three most recent letters
of an arm, oldest letter first, numbered in order of first occurrence in `itertools.product`:

| class | pattern | multiplicity |
| --- | --- | --- |
| `000` | `a = b = c` | 4 |
| `001` | `a = b ≠ c` | 12 |
| `010` | `a = c ≠ b` | 12 |
| `011` | `a ≠ b = c` (the two newest letters agree) | 12 |
| `012` | `a`, `b`, `c` all distinct | 24 |

The prices (denominator `10⁸`), the pattern law `p = (1,3,3,3,6)/16` and `α = 31297/10000` are
printed in `main()`:

    cˣ = (19524041, 19485808, 19118920, 18427601, 18965083)/10⁸
    cʸ = (19328633, 17102590, 15630021, 14404901, 14298801)/10⁸

The cover is grown flow-guided from the `00/00` anchor (state key `(16, 3, 16, 3)`) at the equal
guide prices `(187435, 175675, 166419, 156466, 157655)·10⁻⁶` with `α = 3.49`, then projected and
pruned to the states reachable from that anchor. `verify_cover()` counts **4,912,508 live states and
44,664,265 edges**, of which 13,182,318 carry a half price and 6,158,506 a drop-transfer hole. Those
are the counts the cover-building diagnostics report for the #412 program at the same equal guide
prices, which is consistent with the recolouring leaving the weights, and hence the graph, unchanged;
this directory does not check the two graphs for identity.

The threshold carried by the prices is the Jensen quantity of the two independent words,

    B(cˣ, cʸ, α) = ( Σ_s p_s (−log 4cˣ_s) + Σ_s p_s (−log 4cʸ_s) ) / log α
                 = 0.667407589975.

For comparison, the same formula at the symmetric prices of #412,
`(18751844, 17575320, 16649308, 15653565, 15772518)/10⁸` with `α = 3.49`, gives
**0.673294707924868**, and #412's own rational comparison used `237/352 = 0.673295455`. The
asymmetry in the costs is what moves the threshold from there to `0.667407589975`.

The checks that carry no floating point:

* **The integer Perron inequality.** Each price is rounded *up* to a multiple of `10⁻⁹`; with the
  Perron vector rounded to integers `1 ≤ v_i ≤ 2³¹`, every row satisfies
  `10⁹ v_i − Σ_j ⌈10⁹ w_ij⌉ v_j > 0`, which by Collatz–Wielandt gives `ρ < 1` for the slot-weighted
  matrix. The margin is ample — the minimum row slack is `5 172 546 675 590` against the smallest
  coordinate `23 802 460`, a relative slack of `2.17·10⁻⁴` — so this check does not depend on the
  build reproducing a particular cover state for state.
* **The rational comparison** at `p/q = 267/400`. With multiplicities `f_s = (4,12,12,12,24)` and
  `Σ_s f_s/4 = 16`, the program checks the integer inequality
  `α^{16p} · ( Π_s (4cˣ_s)^{f_s/4} (4cʸ_s)^{f_s/4} )^q > 1`, which holds exactly when `B < p/q`. It
  passes at `p/q = 267/400` with the two sides a factor of about `2` apart and fails at
  `266/399 = 0.66667`, so the exact arithmetic brackets the slot-weighted threshold between those
  two fractions.
* **DP cross-checks of the backtracking rule.** All `341² = 116,281` pairs of words of length at
  most 4, compared against a true LCS table with every tie branch followed, and then 25,000 random
  pairs of lengths 10 to 42 with random tie resolution. `local_checks()` additionally verifies the
  local tie and option rules exhaustively, rebuilds the `512×512` crossing table from literal signed
  scores, checks the prefix and free-position tables, all 24 alphabet permutations, and the five
  class multiplicities `(4,12,12,12,24)`.

The **parameter search is floating point and sits outside the exact checks**: the cover is grown and
projected with float32/float64 power iteration and projected updates, and the printed prices are the
tuned point rounded to `10⁻⁸` (`α` to `10⁻⁴`). What is exact is the check on the cover the run
produces, not the provenance of the prices or of that cover.

## Corrections to the earlier text of this file

Two statements in an earlier version of this file were wrong.

* The Jensen-side gap was given as "`8.2·10⁻⁵` in `γ`". What can be compared is two thresholds under
  the same formula: `267/400 − B = 0.6675 − 0.667407589975 = 9.2410·10⁻⁵`, measured against the
  computed slot-weighted threshold. It is **not** a margin in `γ₄`, and no interval for `γ₄` follows
  from this computation.
* `certify()` was said to re-derive everything from scratch. It does not: `verify_cover()`
  independently reconstructs and rechecks the cover — for every state it re-derives both arms, both
  gates, the outgoing category of each of the 12 slots, the anchor, the drop-transfer projection and
  the hole masks, and it checks that each edge's destination is realised under at least one of the
  two width assignments. `certify()` then checks the Perron inequality and the rational comparison
  against the cover it is handed.

## The step that is not proved

`key()` stores a state up to exchanging the two arms: it takes the minimum of the two encodings, so a
state does not record which physical word its `X` slot holds. `certify()` and the Jensen expression
attach `cˣ_s` to the current `X` slot and `cʸ_s` to the current `Y` slot, while the Jensen average
runs over the four-letter windows of the two *fixed* input words. The transfer between the slot
indexing and the fixed-word indexing is the missing step. `verify_cover()` checks that a destination
is reachable under one of the two width assignments; it does not carry the orientation of the
physical words along a path, and it neither averages nor sums the alternative weights.

A reachable history shows the difference. Start at the `00/00` anchor (word codes `16`/`16`, drop
masks `3`/`3`) and append the letter `1` to the first word only: the arms are word codes `65` and
`16` with drop masks `6` and `3`, and the canonical normalisation in `key()` stores them as
`(16, 3)` and `(17, 2)`, so the arm that received the letter sits in the second slot. The arms have
been exchanged relative to the input words, and the next edge confirms it. Take the match of the
letter `2`: it is category `49 = 30 + 5·3 + 4`, i.e. slot-`X` class `011` with slot-`Y` class `012`,
so it charges `cˣ[011]·cʸ[012]`, whose numerator product is

    18427601 · 14298801 = 263 492 599 606 401.

For the fixed words, `X = 12` and `Y = 20` after dropping the final unmatched `0` in the backtracking,
the two windows sit in the opposite slots — physical `X` has class `012` and physical `Y` has class
`011` — so the fixed-word product that the Jensen expression asks for is

    18965083 · 14404901 = 273 190 143 071 783.

The quotient of the first by the second is **0.964502586527**. The preceding `X`-only edge is class
`011` in both readings, so it does not absorb the difference, and the common factors (`α`, the
uniform `4`-factors, the `10⁻⁸`-denominators) cancel: this is a difference in the inequality itself,
not in its normalisation.

Averaging over the swapped pair does not repair it. Pairing the two globally swapped length-two
inputs, with `a = cˣ[011]`, `b = cˣ[012]`, `c = cʸ[011]`, `d = cʸ[012]` and the printed numerators,
the two slot-path retained products sum to `a²d + acd = 8651121303562360045302` while the
corresponding fixed-word products sum to `abc + acd = 8829823765222576853884`; their quotient is
**0.979761491689**, not 1. That refutes the direct exchange argument for these products. It does not
rule out some other aggregate argument, and it does not contradict the numerical endpoint: the
observation concerns the proof, not the arithmetic.

## What would close it

Two routes, neither carried out here.

* Carry the physical word's orientation through the witness and the edges — a lift of the cover in
  which each state records which slot holds which input word — and redo the Perron and Jensen steps
  on that lift. The prices would then attach to a slot whose word identity is fixed along a path,
  which is what the averaging argument needs.
* Or an exchange-invariant argument that reaches `267/400` without the lift, for instance a charge
  left unchanged when the two slots are exchanged.

The obstruction was pointed out in #602, whose own comparison reaches `255/379 ≈ 0.672823`. That is
weaker than `267/400`: `255·400 = 102000 > 267·379 = 101193`.

## What was run and what was not

`python3 run.py` under Python 3.13.0 and NumPy 2.4.3 prints one JSON line,
`{"interval": ["0", "267/400"]}`, in 263 s of wall time on one core (the program's own timer reads
262 s), with a peak RSS of about 1.9 GiB. `--mode` is not used: the program always runs the full
build and check. That establishes that the job runs, emits its interval, and passes the exact checks
listed above on the cover it builds.

What was not reproduced: the earlier sandboxed runs through `oma.sh`. The pinned tree has no
`tools/oma.sh`, and this directory pins no wrapper script and no log, so the sandbox timings quoted
by earlier versions of this file cannot be regenerated from these materials.

## Credit

* #412 (`mrcoven94-1`) for the program: the two-letter anchor, the canonical single-backtracking
  rule with equal splitting of genuine ties, the gapped drop-transfer profiles, the adaptive cover,
  the integer Perron check and the Jensen comparison.
* #602 for naming the symmetry obstruction between the symmetric key and the per-slot prices, and
  for the exchange-invariant alternative.
