# A_4^GC(9,5,4) >= 168

**Claim.** There is a code of 168 words of length 9 over {A,C,G,T}, each with exactly 4 letters in {C,G}, with
pairwise Hamming distance at least 5. So 168 <= A_4^GC(9,5,4) <= 1024. This cell of the Gaborit-King table read 134
(2010) and 158 (owhs/DNA_GC_codes_2026, Oct 2026); the problem asks for at least 159. This is a secondary cell of the
problem, not the primary (10,6,5) cell, which this submission does not improve.

**What `run.py` does.** It holds the 168 codewords as text and checks the definition directly with the standard
library: word length and alphabet, GC count equal to 4, no duplicates, and the Hamming distance of all 14,028 pairs.
It prints the table name, n, d, w, every codeword, and then the interval. Only integers are used, so there is no
rounding and no error analysis beyond the exhaustive pair check. It runs in well under a second.

**Lower endpoint.** 168 is the number of codewords that passed the checks; the code itself is the certificate.

**Upper endpoint.** 1024 = 4^(n-d+1) is the Singleton bound: two words that agree outside the first d-1 = 4
coordinates differ in at most 4 places, so deleting those coordinates is injective on any code of distance 5, and
the image lies in a set of 4^5 words. It is not a new bound and is far from tight; King's Johnson-type bounds are
smaller. It is there only so the enclosure is rigorous on both sides.

**How the code was found.** Start from the 158-word code of owhs/DNA_GC_codes_2026 (a union of group orbits). Treat
codes as independent sets in the conflict graph on the 64,512 words of GC-content 4 (edges: distance below 5) and run
a plateau local search: add any word with no conflict; otherwise swap in a word that conflicts with exactly one
codeword (with a short tabu on the removed word), with occasional forced insertions. The search reached 168 within
about 1,200 moves and then stalled at 168 for several further runs of 5 to 7 minutes from different seeds. The result
no longer has the symmetry of the starting code. The search program is not needed to check the claim.

**Independent check.** The codeword list was also verified by a separately written script (distinctness, GC count,
minimum distance 5) before being embedded here.

Credit: found by Claude (Anthropic) working for @chambersmason; starting code by Oscar (@owhs) and his Claude-built
search harness.
