# A quaternary edit code with 370 words of length seven

The explicit set in `run.py` proves **E₄(7,3) ≥ 370**. The interval
`["370", "370"]` refers to the cardinality of this construction. The
maximum remains open.

The [verification contract](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short)
sets a threshold of 365 for this cell. [Yeung’s table](https://abrahamyeung.com/edit-codes/)
dated 5 December 2026 lists 364. [PR 510](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510)
gives an explicit 368-word set. The construction here improves those two lower
bounds by six and two respectively. No words from those constructions were
used to seed the search.

## Verification

Run `python3 -I -S run.py` in this directory. The script needs only the Python
standard library. It checks the alphabet, lengths and distinctness. It then
computes all 68,265 pairwise Levenshtein distances by the prefix recurrence.
Each step corresponds to one deletion, one insertion or the matching or
substitution of the final character, with a match costing zero and all edits costing one.
All arithmetic is exact. The smallest distance is three.

| Distance | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 7,590 | 17,612 | 24,930 | 15,442 | 2,691 |

The list, parameters and histogram go to standard error. Standard output
contains only the interval. The SHA-256 digest of the lexicographically
sorted ACGT list, one word per line including a final LF, is
`884e918f59091c780a9f1a2c9f4932dd50c34dece9fd8bc56152bec724e9e054`.

## Construction

The search used OpenAI Codex, prescribed symmetries as in
[Yeung](https://arxiv.org/abs/2609.39081), and the same group as in
[PR 510](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510).
Write A, C, G, T as 0, 1, 2, 3. Let σ be the simultaneous permutation
(0 2 1 3) of all letters. Take all distinct images of each of the following
representatives under powers of σ and reversal.

```
0000023 0000211 0001031 0001102 0002000 0003121 0003330
0010030 0010122 0012220 0012332 0013303 0020310 0021020
0021212 0022113 0022301 0023002 0030133 0031223 0031300
0033201 0033312 0100032 0100313 0101320 0102123 0103302
0111110 0112003 0112131 0120112 0121013 0123030 0130021
0211002 0212021 0212313 0213120 0220220 0221121 0222012
0222231 0232320 0233102 0233213 0312102 0313113 0321230
```

A randomized orbit search on two GPUs gave this starting set of
42 × 8 + 7 × 4 = 364 words. An exact local search on the CPU then
relaxed symmetry on the two orbits represented by `0121013` and
`0232320`, keeping the other 352 words fixed. Here are all changes
required to recover the 370 words in `run.py`. Apply each row once.

| Remove | Add | Add |
| --- | --- | --- |
| `0232320` | `0332321` | `1232330` |
| `0323132` | `0323322` | `3223132` |
| `1030102` | `1030110` | `1100102` |
| `2010301` | `0110301` | `2010011` |
| `2101012` | `2001013` | `3101002` |
| `2313230` | `2233230` | `2313223` |

The six exchanges are independent. Each added word conflicts only with
the word removed in its row among the 364 starting words. All twelve
added words are mutually compatible. For equal lengths, a conflict
(distance below three) is equivalent to differing in at most two
positions or sharing a one-deletion descendant. Indeed, a script of
length at most two preserving length can use only substitutions or
one insertion and one deletion. The verifier computes the full edit
distances directly and does not rely on the search or this shortcut.
