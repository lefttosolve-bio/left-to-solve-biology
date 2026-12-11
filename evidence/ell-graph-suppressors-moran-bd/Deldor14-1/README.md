# Ell-graphs suppress selection through order 42

For the Birth–death Moran process on the ell-graph of even order \(N=2n+2\), with one mutant placed uniformly, the fixation probability is strictly below the complete-graph value for every fitness \(r>1\), for every even order from 6 through **42**. The previous explicit rational-function certificate in the open record stops at 40. Orders 6, 8 and 10 were proved by Alcalde Cuesta, González Sequeiros and Lozano Rojo (PLoS ONE 2017).

## What is computed

States are mutant counts in the two halves of the core clique together with the two tip bits. Swapping the halves, and swapping the tips with them, is a graph automorphism, so the chain lumps onto those counts. Edge rates are counted by parent–target pairs and multiplied by \(n+1\) on core vertices and by \(2n\) on tips, which clears the degrees \(2n\) and \(n+1\). For every order at most 14 the lumped rates are checked against an independent enumeration of the full \(2^N\)-state chain.

On the transient states, ordered by mutant count, the fixation equations are \((L+rU)f=rb\). A modular projection and Berlekamp–Massey only propose a denominator. The program then solves the equation degree by degree over the integers. Every division must be exact and the next degree must vanish, so the proposed denominator is certified by the residual, not by the modular arithmetic.

Uniform initialization makes the fixation probability the corresponding average of the core-singleton and tip-singleton solutions. Write it \(P/D\). The Moran value is \(r^{N-1}/(1+\cdots+r^{N-1})\). The numerator of the difference, after clearing the positive factor \(D(1+\cdots+r^{N-1})\), is shifted to \(r=1+t\). Its coefficients are nonnegative, the constant term is zero, and a later coefficient is positive, so the difference is positive for every \(t>0\). The same shifted polynomial reproduces the closed forms of the gap at neutrality and at infinite fitness.

The run prints \([42,42]\): every even order from 6 through 42 has been certified.
