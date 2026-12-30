# dna-codes-constant-gc-content: certified enclosure

Problem: https://lefttosolve.com/biology/dna-codes-constant-gc-content

Method: A_4^GC(n,d,w) is the maximum size of a set of length-n words over {A,C,G,T}, each
with exactly w letters in {C,G}, with pairwise Hamming distance >= d. A_4^{GC,RC} additionally
imposes d_H(x, revcomp(y)) >= d for all x,y including x=y.

Primary target: a constant-GC DNA code with n=10, d=6, w=5 and at least 153 codewords,
beating the previous best lower bound A_4^GC(10,6,5) >= 152.

## Certification

The checker verifies length 10, exactly 5 letters in {C,G} per word, pairwise Hamming
distance >= 6, no duplicates, and size >= 153. The certified quantity is the code size
M for A_4^GC(10,6,5); output interval [153, 153] certifies M >= 153.

## References

- Gaborit and King, DNA codes tables (last updated 2010).
- owhs/DNA_GC_codes_2026 (GitHub, 14 Oct 2026): improved lower bounds.
- King, EJC 2003; Gaborit-King 2005; Chee-Ling 2008.
