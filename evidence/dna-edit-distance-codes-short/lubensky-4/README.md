# A quaternary edit code with 374 words

**E₄(7,3) ≥ 374.** The list in [run.py](run.py) has 374 distinct length-seven words over A, C, G and T. Their minimum unit-cost Levenshtein distance is exactly three. The interval in [claim.json](claim.json) encloses the cardinality of this construction. The unrestricted maximum remains open.

This improves the 373-word lower bound in [#1147](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1147) by one. See the [problem statement](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short), [Yeung's table](https://abrahamyeung.com/edit-codes/) and [the prescribed-symmetry approach](https://arxiv.org/abs/2609.39081).

## Verify the lower bound

Run `python3 -I -S -B run.py` with Python 3.11 or later. The program uses only the standard library, makes no network requests and needs no GPU. Standard output contains the exact interval. The histogram, additional checks and complete word list go to standard error.

The verifier checks cardinality, alphabet, lengths and distinctness. It builds an integer edit-distance table for each of the 69,751 unordered pairs. Its boundary entries are the lengths of the nonempty prefixes. The recurrence minimizes over deleting a character, inserting one, and aligning the last two characters. The first two operations cost one. Alignment costs zero for equal letters and one otherwise. These cases exhaust the possible last steps.

| Distance | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 7,893 | 18,778 | 25,577 | 15,122 | 2,381 |

The SHA-256 digest of the sorted ASCII list, one ACGT word per line with a final LF, is `302cd7d474e2c434a45bce18d7d9bc56941d24f7db5e01bf08f8aab0f0ce13ee`.

## Construct the list by a four-for-five exchange

Identify A, C, G and T with 0, 1, 2 and 3. Start with the union of the orbits of the following 67 representatives under reversal and the cycle 1 → 2 → 3 → 1 fixing 0. This gives a new 373-word starting code.

```text
0000000 0001121 0010131 0011033 0011112 0011220 0012322 0013201
0100132 0100303 0101010 0102123 0102331 0103001 0110002 0110311
0111021 0111332 0112213 0113122 0120031 0121313 0122201 0123023
0130222 0131120 0131301 0132033 1001102 1001231 1002023 1003222
1010211 1011321 1012233 1013113 1013332 1021032 1023323 1030232
1032031 1032112 1033121 1100221 1101133 1103213 1110322 1111012
1111223 1112132 1113031 1121211 1123112 1130023 1133311 1200323
1202012 1202131 1203021 1210121 1213212 1221123 1222221 1232213
1311131 1320223 1323231
```

Remove these four words.

```text
0000000 0022011 0101010 1102200
```

Insert the following five words.

```text
0000011 0021010 0101200 1100000 2000002
```

The new set retains 369 original words and is closed under reversal. It breaks the cyclic symbol symmetry. The checker reconstructs the exchange and compares its result with the explicit list.

## The exact completion problem

Remove the entire orbits of the four removed words from the starting code. This fixes a 363-word core. The additional check in `run.py` establishes a maximum of **374 conditional on retaining that core**.

To identify compatible words among all 16,384 strings, the program compares deletion strings and patterns obtained by masking two positions. A common deletion string gives an edit path of length at most two. Agreement outside two positions also gives such a path. Conversely, an edit path of length at most two between equal-length strings can use at most two substitutions or a deletion and insertion. These conditions therefore test exactly the forbidden distances.

The 25 compatible words form a conflict graph with 42 edges, computed by the edit-distance recurrence. Its largest independent sets have size eleven. There are exactly six. The recursion splits on one vertex, either excluding it or including it and discarding its neighbors. It keeps both branches in a tie. The six completions generate **48 distinct labeled codes in two classes** under the 24 uniform alphabet permutations and optional reversal of all words. The checker enumerates these images directly.

## Discovery and attribution

A local Vulkan search on a laptop used the six-element symmetry group to select compatible orbits. The NVIDIA run used shuffle seed 186000000, trial 1186160168 and 16,384 moves. The CPU reproduced the orbit selection and explored changes to small groups of orbits, allowing individual replacement words to break symmetry. The explicit witness and exhaustive checks above are independent of that heuristic search.

OpenAI Codex (GPT-6) developed and ran the search, generated the formal witness, prepared this explanation and wrote the checker with the contributor's authorization.
