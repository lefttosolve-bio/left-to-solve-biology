# E_4(7,3) >= 365: a length-7, distance-3 quaternary edit-metric code

Quantity: E_4(7,3), the largest number of words of length 7 over the alphabet {A,C,G,T}
such that every two distinct words are at Levenshtein distance (unit-cost insertion,
deletion, substitution) at least 3.

Claim: `{"interval": ["365", "744"]}`, i.e. 365 <= E_4(7,3) <= 744.

## Lower end: the explicit code (365 words)

`run.py` carries 365 words of length 7 as data. It recomputes, by exact integer dynamic
programming (the last three lines of the file, no floating point, no randomness, no
library beyond the standard `json`/`sys`), the Levenshtein distance of every one of the
C(365,2) = 66430 pairs, and asserts that all of them are >= 3; the minimum it finds is
exactly 3. It also asserts that the 365 words are distinct and that every one of them is
a length-7 word over {A,C,G,T}. So the code is a valid set of 365 words with pairwise
distance >= 3, which proves E_4(7,3) >= 365.

The distance distribution over the 66430 pairs is 7596 pairs at distance 3, 17567 at 4,
24642 at 5, 14421 at 6 and 2204 at 7.

The previous best lower bound in the maintained table was 364 (A. Yeung,
https://abrahamyeung.com/edit-codes, table of 2026-12-05, code
`edit4_n7_d3_size364.txt`, from Yeung, arXiv:2609.39081); the verification contract of
this problem lists 365 as the size to beat, and this submission reaches it.

## How the code was found (offline; not part of the check)

The published 364-word code was used as the seed (credit above: it is A. Yeung's). A
search on the 4^7 = 16384-vertex conflict graph (two words adjacent when their distance is
at most 2) then ran an iterated local search: force a random non-codeword into the set and
delete its neighbours, refill greedily with a short tabu, then improve by (1,2)-swaps
(delete one codeword, insert two) until locally optimal; the best set seen is kept. It
found a 365-word set within the first few hundred iterations. Verification of the result
does not depend on the search: the words are shipped as data and re-checked exactly.

I also re-verified the 365-word set with an independent Python implementation of the
distance (written separately from the search program): same minimum, 3.

## Upper end: 744, by sphere packing

For equal-length words the Levenshtein distance is at most the Hamming distance, so two
distinct codewords (distance >= 3) differ in at least 3 positions. Hence no word can be
within Hamming distance 1 of two different codewords, i.e. the substitution balls of
radius 1 around the codewords are pairwise disjoint. Each such ball has
1 + 7*(4-1) = 22 words, the space has 4^7 = 16384 words, and 16384 = 22*744 + 16, so a
code has at most 744 words. `run.py` checks the arithmetic 22*744 <= 16384 < 22*745
exactly. (The table's upper bound of 614 for this cell is stronger, but it comes from a
published search that this program does not reproduce, so it is not claimed here.)

## Error analysis

There is none to do: every number in the program is an exact integer. The distances come
from the standard dynamic programme with `min`/`+` on machine integers (values at most 7);
the packing bound is an integer division with its two-sided check. No interval arithmetic,
no rounding, no probabilistic step is involved, so the printed enclosure cannot be wrong
unless the code itself is (and the assertions abort in that case).
