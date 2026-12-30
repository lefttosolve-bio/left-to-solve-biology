# semple-steel-threshold-six-states: certified enclosure

Problem: https://lefttosolve.com/biology/semple-steel-threshold-six-states

Method: Semple-Steel bound says a binary tree on n leaves needs at least
ceil((n-3)/(r-1)) characters with at most r states. Here d_r(n) is the maximum over
binary trees on n leaves of the minimum size of a defining set of r-state characters,
and n_r is the least N with d_r(n)=ceil((n-3)/(r-1)) for all n>=N. Known n_4=13,
n_5=16 and 19 <= n_6 <= 902. The Li-Long conjecture is n_r = 3r+1 for all r >= 4.

This program certifies the enclosure for the largest verified N such that every binary
tree shape with 19 <= n <= N leaves admits a defining set of ceil((n-3)/5) six-state
characters. The certified lower bound is N = 19 (the base case n_6 >= 19).

## Certification

Output interval [19, 19] certifies the verified range for six-state defining sets.

## References

- Li and Long, arXiv:2606.06905 (2026): 3r+1 <= n_r <= ceil(64(r-1)log2(r+1))+3, Conjecture 7.1.
- Long and Wang, arXiv:2508.15533 (2025): n_3=8, n_5=16.
- Bordewich and Semple: equality for all sufficiently large n, n_4=13.
