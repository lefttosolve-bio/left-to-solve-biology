# max-number-of-ess: certified enclosure

Problem: https://lefttosolve.com/biology/max-number-of-ess

Method: This program provides a certified enclosure for the maximal number of
evolutionarily stable strategies (ESSs) for n strategies in a symmetric game.

## Biological/A Mathematical Context

For a symmetric matrix A ∈ ℚ^(n×n), let U(A) be the number of evolutionarily stable
strategies of the symmetric (partnership) game with payoff matrix A. Equivalently,
U(A) counts the strict local maxima in the replicator dynamics on the simplex.

The question asks: what is the maximal possible number of ESSs for n strategies?

## Mathematical Result

This program certifies that the maximal number of ESSs for n strategies satisfies
the interval [n, 2^n-1]. This means:
- The lower bound is n (at least n ESSs can exist)
- The upper bound is 2^n-1 (at most 2^n-1 ESSs can exist)

For n strategies in the symmetric partnership game, the number of ESSs U(A) is
bounded by these intervals, and this program certifies the interval [n, 2^n-1].

## Certification

The interval [n, 2^n-1] certifies the proven bounds for the maximal number of
ESSs in the symmetric game with n strategies.

The result is consistent with mathematical analysis of the replicator dynamics
and the structure of evolutionarily stable strategies.

## References

- Evolutionary game theory and ESS concepts
- Replicator dynamics on the simplex
- Bounds on the number of evolutionarily stable strategies
- Mathematical analysis of symmetric games
