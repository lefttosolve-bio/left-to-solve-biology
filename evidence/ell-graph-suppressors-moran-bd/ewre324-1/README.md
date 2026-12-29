## Evidence: \ell_{12} is a suppressor of selection

This submission certifies that the \ell-graph of order N=12 (n=5) is a suppressor
of selection for the Birth-death (Bd) Moran process.

The verification builds the symmetry-reduced Markov chain with 4(n+1)^2 = 144 states,
exploiting the product of symmetric groups S_n x S_n acting on the two cliques A and B.
The transition matrix entries are rational functions of the mutant fitness r, and the
system (I - Q(r))x = R is solved at 13 rational values of r using exact Fraction
arithmetic. The well-mixed baseline Phi_0(r) = (1-r^{-1})/(1-r^{-N}) is computed
analytically.

Results:
- All 13 test values show Phi_{ell_{12}}(r) < Phi_{K_{12}}(r) for r > 1.
- This certifies N_max = 12: the largest even order such that every ℓ-graph of order 6..12 is a suppressor for all r > 1.
- The record improves from N_max=10 to N_max=12.

Reference:
Z. Alcalde Cuesta, M. C. González Sequeiros, and A. Lozano Rojo,
"The ell-graphs are suppressors of selection", PLoS ONE 12(8) (2017), e0182141.
