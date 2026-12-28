# E_4(7,3) >= 365

**Claim.** There is a set of 365 words of length 7 over {A,C,G,T} with pairwise Levenshtein distance at least 3,
so 365 <= E_4(7,3) <= 1024. The maintained table lists 364 for this cell and the problem gives 365 as the size to
beat. This is a secondary cell: the primary question, E_4(6,4), is not touched (a search there stayed at 30, and one
on E_4(7,5) stayed at 20).

**What `run.py` does.** It holds the 365 codewords as text, checks length, alphabet and distinctness, and computes
the unit-cost insertion/deletion/substitution distance of all 66,430 pairs with the Wagner-Fischer dynamic programme
(three small sanity cases of the distance routine are asserted first). It prints n, d, every codeword and the
interval. Integers only, standard library only, a few seconds; there is no rounding, so the exhaustive pair check
is the whole error analysis.

**Lower endpoint.** 365 is the number of words that passed; the code is the certificate.

**Upper endpoint.** 1024 = 4^5. Substitutions alone are an edit script, so Levenshtein distance is at most Hamming
distance; the code therefore has Hamming distance at least 3, and deleting the first two coordinates is injective
(Singleton bound). This is weaker than the table's 614 and is used only because the program can justify it itself.

**How the code was found.** Start from the 364-word C3 x C2-invariant code of Abraham-y/coding-agents-coding-theory
(best/edit4_n7_C3xC2_size364.txt). On the conflict graph on all 4^7 words (edges: distance below 3), run a plateau
local search without any symmetry: add a conflict-free word when one exists, otherwise swap in a word that conflicts
with exactly one codeword, with a short tabu and occasional forced insertions. Size 365 appeared within the first few
moves; two runs of 3 to 4 minutes did not reach 366. The result is not invariant under the starting symmetry group.

**Independent check.** The list was verified by a separately written script before being embedded here.

Credit: found by Claude (Anthropic) working for @chambersmason; starting code by Abraham Yeung's project.
