# A_4^GC(9,5,4) >= 172

**Result.** An explicit code of 172 words of length 9 over {A,C,G,T}, each with exactly 4 letters in {C,G}, any two
differing in at least 5 positions. This beats the record of 158 listed on this problem's page (owhs/DNA_GC_codes_2026,
14 Oct 2026); earlier values were 134 (Gaborit-King table, 2010, from Chee-Ling 2008) and 134 (Aboluion PhD thesis,
Glamorgan 2011, table of best known max_w A_4^GC(n,d,w)). This is a lower bound only; no upper bound is claimed.

**Method.** Local search over the 64,512 words of length 9 with GC-content 4, seeded with the 158-word code from
owhs/DNA_GC_codes_2026 (codes/GC_n9_d5.txt, verified valid before use). The search repeatedly (i) adds any word at
distance >= 5 from the whole code, (ii) swaps in a word that conflicts with exactly one codeword (with a tabu list),
and (iii) when stuck, forces in a word with 2-3 conflicts and removes those conflicts, restarting from the best code
after long plateaus. Written in C, single core; the 172-word code appeared within about 10 seconds and no larger code
was found in a 10-minute run.

**Error analysis.** None is needed: the quantity is an integer and the certificate is exact. run.py embeds the 172
codewords and checks, with exact integer arithmetic and only the standard library, that there are no duplicates,
every word has length 9, uses only A,C,G,T and has exactly 4 letters in {C,G}, and that all 14,706 pairs have
Hamming distance >= 5. It exits with an error otherwise, and prints the interval [172, 172] on success. The code was
also checked by the independent C program that found it.

**Credit and tools.** Bassem Abi-Farah (GitHub babifarah9). Search code and checker written and run by Claude
(Anthropic, claude-opus-5-5) at his direction.
