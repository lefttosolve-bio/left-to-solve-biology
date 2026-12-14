# A_4^GC(9,5,4) >= 172

**Claim.** There is a set of 172 words of length 9 over {A,C,G,T}. Every word has exactly 4 letters in {C,G}, and any
two distinct words have Hamming distance at least 5. Hence 172 <= A_4^GC(9,5,4) <= 1024.

This is one of the secondary cells named in the problem statement. The problem gives 158 as the current lower bound
(owhs/DNA_GC_codes_2026, October 2026; Gaborit-King table 2010: 134) and asks for at least 159. An open pull request
(#60) claims 168. 172 beats both. The primary cell A_4^GC(10,6,5) is **not** improved here: our searches there stopped at 152,
the known value.

## What `run.py` checks

The 172 codewords are stored as text inside `run.py`. Using only the standard library and integers, it checks:

1. each word has length 9 and uses only A, C, G, T;
2. each word has exactly 4 letters from {C, G};
3. no word appears twice;
4. all C(172,2) = 14,706 unordered pairs are at Hamming distance at least 5.

Two small assertions test the distance routine first. Any failed check stops the program with an error. If all
checks pass, it prints the parameters, the size, the codewords, and the interval `["172", "1024"]`.

**Error analysis.** No floating point, rounding or randomness is involved. The program checks every pair exhaustively,
so the lower endpoint is exactly the number of words that passed every check. The run takes well under a second.

**Upper endpoint.** 1024 = 4^(9-5+1) is the Singleton bound. Delete the first d-1 = 4 coordinates. Two codewords that
became equal would differ in at most 4 places, so the deletion is injective on a code of minimum distance 5. This is
not a new upper bound and it is far from tight. It is included only so that the printed interval is a rigorous
enclosure of A_4^GC(9,5,4). King's Johnson-type bounds (EJC 2003) are smaller.

## How the code was found (not needed to check it)

The conflict graph has the 64,512 words of length 9 with GC-content 4 as vertices, with an edge for each pair at
distance below 5. A code is an independent set in this graph. We started from the public 158-word code of
owhs/DNA_GC_codes_2026 and ran an iterated local search in C of the Andrade-Resende-Werneck kind (2-improvements via
1-tight vertices, forced-insertion perturbations, ARW acceptance rule). The search used no symmetry. It reached 169 within about 20 s and 172 shortly after. Three runs
from different seeds and starting points stalled at 172, and a large-neighbourhood exact re-optimisation also stopped there. The final code shares 87 words with
the starting code. The search program is not part of the certificate. Before embedding, the list was rechecked by a
separate numpy script (all pairwise distances, GC counts, distinctness).

## References and credit

- P. Gaborit, O. D. King, Linear constructions for DNA codes, Theor. Comput. Sci. 334 (2005); O. D. King, Bounds for
  DNA codes with constant GC-content, Electron. J. Combin. 10 (2003); tables at rambutan.umassmed.edu/king/dnacodes.html.
- owhs/DNA_GC_codes_2026 (GitHub, Oct 2026): the 158-word starting code.
- D. V. Andrade, M. G. C. Resende, R. F. Werneck, Fast local search for the maximum independent set problem,
  J. Heuristics 18 (2012): the local-search scheme.

Computation by Claude (Anthropic) for pankajarm.
