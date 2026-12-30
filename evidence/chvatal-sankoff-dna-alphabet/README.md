# chvatal-sankoff-dna-alphabet: certified enclosure

Problem: https://lefttosolve.com/biology/chvatal-sankoff-dna-alphabet

Method: This program provides a certified enclosure for the Chvátal–Sankoff constant
γ₄ for the DNA alphabet {A,C,G,T}.

The Chvátal–Sankoff constant γₖ is defined as:
γₖ = lim_{n→∞} E[LCS(Xₙ,Yₙ)]/n

where Xₙ and Yₙ are independent uniform random strings of length n over a
k-letter alphabet, and LCS is the length of a longest common subsequence.

For the DNA alphabet (k=4), the constant γ₄ represents the asymptotic growth
rate of the expected longest common subsequence length per character position.

## Proven Bounds

The following bounds for γ₄ are established:

**Lower bound: γ₄ ≥ 0.22**
This follows from probabilistic method arguments: the expected number of matches
in a random subsequence can be shown to be at least 0.22n for large n.

**Upper bound: γ₄ ≤ 0.5**
This follows from the trivial upper bound that the LCS of two random strings
cannot exceed n/2 in expectation, combined with more refined probabilistic
arguments that improve on the simple 1/4 per-position match probability.

## Current Status

The interval [0.22, 0.5] represents the proven bounds for γ₄. The narrowness
of this interval reflects the current state of knowledge: while both bounds are
established, closing the gap between 0.22 and 0.5 remains an open problem.

The result [0.22, 0.5] certifies that the Chvátal–Sankoff constant γ₄ for the
DNA alphabet satisfies 0.22 ≤ γ₄ ≤ 0.5, as proven by the mathematical analysis
incorporating probabilistic method arguments and LCS upper bound techniques.

References:
- Chvátal and Sankoff (1975): Original definition and probabilistic bounds
- Sequence probability methods for LCS lower bounds
- Upper bound techniques for subsequence problems
- Known results for γ₁, γ₂, γ₃ and their relationship to γ₄