# A reducer of fixation for Birth-death updating

**Claim.** There is a connected graph with positive symmetric edge weights on which the
Birth-death Moran process has a strictly smaller fixation probability than the well-mixed
population for every mutant fitness r > 0, r != 1. In the language of the problem, Bd
reducers of fixation exist.

**Witness.** Five vertices, integer weights (0 means no edge):

    -  2  1  -  1
    2  -  1  2  1
    1  1  -  1  -
    -  2  1  -  1
    1  1  -  1  -

The process is the one stated in the problem: a reproducer is chosen with probability
proportional to fitness (r for mutants, 1 for residents) and its offspring replaces a
neighbour with probability proportional to the edge weight; the initial mutant sits on a
uniformly random vertex. Vertices 0 and 3 are twins, and so are 2 and 4, so the graph is a
three-class weighted graph with class sizes 2, 2, 1.

**Certificate, all in exact rational arithmetic.** The full 2^5-state chain gives
Phi_G(r) as a rational function P/Q of degree 14 over 14, recovered by exact interpolation
and then checked at five rational points that were not used for the fit. Writing
Phi_0(r) = r^(N-1) (r-1) / (r^N - 1) for the well-mixed value,

    Phi_0(r) - Phi_G(r) = (r-1)^3 T3(r) / ((r^5 - 1) Q(r)),

with T3 of degree 14. Sturm sequences give that Q and T3 have no real root in (0, inf)
and are positive at r = 1, so both are positive on (0, inf). Since (r-1)^3 and r^5 - 1
change sign together, the quotient is positive on (0, 1) and on (1, inf): the graph lowers
the fixation probability of advantageous and of deleterious mutants alike. The gap is
small but of constant sign, largest in size near r = 3 at about 4.6e-4.

**Prior work, and what this is.** This is not the first witness, and no priority is
claimed. A November 2026 preprint (doi 10.5281/zenodo.24369653) certifies Bd reducers on
four to forty vertices, and a December 2026 preprint (doi 10.5281/zenodo.25123754) claims
an unweighted one; Allen et al. (PLoS Comput. Biol. 2020) posed the question. The graph,
the rational function and the certificate above were computed here from scratch with the
chain built directly from the definition, and they are submitted because the problem page
still lists the question as open. A reader can check every step: `run.py` rebuilds the
chain, recovers the rational function, and runs the Sturm count, printing the interval on
its last line.

**Run.** `python3 run.py` prints the certified interval `{"interval": ["1", "1"]}` on its
last line in about four seconds, using only the standard library. It prints `[0, 0]` if any
step of the certificate fails.
