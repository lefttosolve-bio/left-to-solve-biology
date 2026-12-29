# A quaternary edit code with 376 words

**E₄(7,3) ≥ 376.** The explicit list in [run.py](run.py) has 376 distinct words of length seven over A, C, G and T. Its minimum unit-cost Levenshtein distance is exactly three. This improves the 374-word construction in [#1193](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1193) by two. The interval in [claim.json](claim.json) records the exact size of the construction. The unrestricted maximum remains open.

See the [problem statement](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short), [Yeung's table](https://abrahamyeung.com/edit-codes/) and the [prescribed-symmetry approach](https://arxiv.org/abs/2609.39081).

## Verification

Run `python3 -I -S -B run.py` from this directory. The standard-library checker verifies the size, alphabet, lengths, uniqueness and all 70,500 unordered pairs by dynamic programming. Insertion, deletion and substitution each cost one.

| Distance | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 7,916 | 18,800 | 26,057 | 15,188 | 2,539 |

## Construction

Associate 0, 1, 2 and 3 with A, C, G and T. Start from the 68 representatives in `REPS` and take their orbits under the three-cycle on 1, 2, 3 and word reversal. This gives a symmetric code of 370 words. Removing 15 words and adding 21 gives the displayed solution, with 355 words retained. The two sets are in `verify_exchange`. The search first reached 375, then added `3000020` (TAAAAGA). The final code has no nonidentity symmetry under common alphabet permutations and optional reversal.

## A local maximum with a fixed set of 351 words

Deleting every orbit touched by the 15 removals leaves 351 words. The checker enumerates all 4⁷ words. Two length-seven words are within two edits if and only if either they agree outside some pair of positions, or they share a length-six subsequence. These cover the two substitutions and the deletion-insertion cases, respectively. Using these signatures leaves exactly 64 words at distance at least three from the fixed set.

The graph joining pairs of those 64 words at distance below three has 186 edges. For a live vertex set, the independence number adds across components. Within a component, branch on excluding a vertex or including it and deleting its neighbors. This gives a maximum of 25 additional words. A second traversal collects all six completions of that size. The resulting 376-word codes have 357 words in common. All six belong to a single equivalence class with 48 labeled images. This calculation proves optimality only for codes containing the specified 351 words.

The search ran on the contributor's laptop. OpenAI Codex (GPT-6) developed and ran the search and prepared this verifier with the contributor's direction. Verification needs no network, GPU, external data or search software.
