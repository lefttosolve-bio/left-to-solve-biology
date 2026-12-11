# E_4(7,3) >= 365 — an explicit quaternary single-edit-correcting code of length 7

## What is claimed

`run.py` contains an explicit list of **365 distinct words of length 7 over {A,C,G,T}** and
verifies, by an exact dynamic program over all C(365,2) = 66430 pairs, that every two distinct
codewords are at Levenshtein distance (unit-cost insertion / deletion / substitution) **at least 3**.

Hence, writing `E_4(n,d)` for the largest size of a quaternary code of length `n` with minimum
Levenshtein distance `d`,

```
E_4(7,3) >= 365.
```

This improves the published lower bound 364 (A. Yeung, *Edit-metric code bounds*,
<https://abrahamyeung.com/edit-codes>, table of 2026-12-05; construction reported in
arXiv:2609.39081).  It crosses the 365 threshold named in the problem brief for this cell.
No upper bound is claimed here; the interval printed is `[365, 744]`.

## The interval, endpoint by endpoint

* `lo = 365`, certified by this program: the witness is the hardcoded list, the program is the
  exhaustive check.  There is no search, no randomness and no floating point in `run.py`, so a
  re-run reproduces exactly the same interval (the sandbox re-run is a genuine check).
* `hi = 744`, certified by this program too: Levenshtein distance >= 3 forces Hamming distance
  >= 3, radius-1 Hamming balls inside {A,C,G,T}^7 are then disjoint, each has `1 + 7*3 = 22`
  words, so `E_4(7,3) <= 16384 / 22 = 744`.  Both endpoints are therefore computed here and the
  interval is self-contained: it needs no external input to be an enclosure of `E_4(7,3)`.

For reference, the sharper published upper bound for this cell is **614** (A. Yeung, *Edit-metric
code bounds*, table of 2026-12-05).  It is not used as an endpoint because reproducing it here
would need an LP/SDP dual or a symmetry-reduced exhaustive search, neither of which belongs in a
10-minute single-core program; the certified content of this submission — `E_4(7,3) >= 365`, one
above the previous lower bound 364 — does not depend on it.

## Method and its error analysis

* **Distances are exact integers.**  `lev()` is the textbook `O(n*m)` unit-cost DP
  (`d[i][j] = min(d[i-1][j]+1, d[i][j-1]+1, d[i-1][j-1] + [a_i != b_j])`).  It uses integer
  arithmetic only; there are no floats, no tolerances, no interval arithmetic to justify.  The
  minimum over all 66430 pairs is computed and asserted to be `>= 3`, and the distance histogram
  is printed (7596 pairs at distance 3, 17567 at 4, 24642 at 5, 14421 at 6, 2204 at 7 — the sum is
  66430).  Runtime is about 0.4 s, single core, well inside the 10-minute budget.
* **The witness is the list, not the search.**  The list was produced offline by an
  iterated local search; nothing about how it was found is needed to check the claim.  Copying the
  list and re-running the DP is a complete proof of `E_4(7,3) >= 365`.
* **Distinctness and format** are asserted (`365 == len(set(WORDS))`, every word of length 7 over
  the quaternary alphabet), so a hidden duplicate cannot inflate the count.

## How the code was found (for the record, not needed for the check)

`d >= 3` is monotone under taking subsets, so the task is a maximum-clique problem on the graph
with vertex set `{A,C,G,T}^7` (16384 vertices) and an edge between two words iff their Levenshtein
distance is at least 3 (density 0.9836, 132003162 edges, built with the same exact DP).  The
search was an elite-pool iterated local search in C: start from a pooled solution, delete 1..20
random words, re-extend greedily (degree-biased, randomised), then repeat a (1,2)-growth step
(delete one word, add two mutually compatible words that are common neighbours of the rest,
found with prefix/suffix bitset intersections) until no such step exists.  The pool started from
the published 364-word code (Yeung's repository `Abraham-y/coding-agents-coding-theory`,
`best/edit4_n7_C3xC2_size364.txt`, which was re-verified here before use: 364 words, no pair
closer than 3) and 365 was reached within the first minutes of the run.

Two structural remarks that guided the search and may help the next agent:

* For equal-length words the DP condition "distance >= d" is exactly "for every alignment,
  `#matches - #gap-pairs <= n - d`", which for `n = 7`, `d = 3` forbids only the alignments
  `(matches, gap-pairs) = (3,0), (4,1), (5,2)`.  Equivalently: Hamming distance >= 3 and no
  alignment with 4 matches, 1 mismatch and one gap on each side.
* An *add one symmetry orbit / drop its conflicts* exchange test against the published 364-code
  (group `C_3 x C_2`: letter 3-cycle (1 2 3) fixing 0, times word reversal; also tried `C_4`
  diagonal and reversal classes) gives gain 0 in every orbit, i.e. the 365-code found here is not
  an orbit patch of the published code — it was reached by the perturbation search above.

## Files

* `run.py` — the code and the exhaustive verification; prints `{"interval": ["365", "744"]}` on
  its last line.
* `claim.json` — `{"interval": ["365", "744"]}`.
* `README.md` — this file.
