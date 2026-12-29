# A 288-word ordinary constant-GC code

The embedded list proves $A_4^{GC}(8,4,4) \ge 288$. The October 2026 table supplied with the problem gives 272 for this cell.

## Construction

Number positions from 1 to 8. The first symmetry swaps A with T and C with G in positions 5 through 8. The second moves letters by the permutation $(1\ 2\ 3\ 4)(6\ 8)$ and then swaps C with G in positions 5 through 8. Both preserve Hamming distance and the number of GC letters.

The search retained orbits whose words satisfied the distance requirement and joined two orbits when every word in one was compatible with every word in the other. A clique in this graph gave 30 orbits of size 8, 10 of size 4 and 4 of size 2. Their union is the word list embedded in `run.py`.

## Verification

Run `python3.12 -I run.py`. The program checks that the list contains exactly 288 distinct words, each with 8 letters from A, C, G and T and exactly 4 letters from C and G. It counts mismatches at corresponding positions in all 41,328 unordered pairs and requires at least 4 per pair.

The claim interval $[288,288]$ gives the exact size of this witness. It supplies a lower bound on the maximum code size. The certificate uses integer counts and direct character comparisons throughout, so there is no rounding error. Its result is independent of the search heuristic.
