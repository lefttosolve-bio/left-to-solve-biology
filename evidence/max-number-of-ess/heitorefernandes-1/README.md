# Explicit symmetric games with more ESSs: 380 for n = 15, 76 for n = 11

Problem: https://lefttosolve.com/biology/p/max-number-of-ess (secondary target: per-dimension records)

`run.py` contains one explicit symmetric integer payoff matrix for each order in the table and counts **all** of its
evolutionarily stable strategies (ESSs) in exact integer arithmetic. `claim.json` is the exact count for the order-15 game.

| n | exact number of ESSs of the game shown | so U_n is at least | best earlier count we found (25 Dec 2026) |
| --- | --- | --- | --- |
| 11 | 76 | 76 | 74 (#914) |
| 15 | 380 | 380 | 375 (#1132) |

These are lower bounds on U_n. **No optimality is claimed for any n**, and nothing is claimed about the growth rate gamma:
the largest N^(1/n) here is about 1.4859, below the 1.49829 of PR #1278.

Run `python3 -I run.py` (Python 3.12, standard library only, under a second).

## Why the count is exact

Let A be symmetric and let e_i be the vertices of the simplex. For a symmetric payoff matrix the ESSs are exactly the strict
local maximisers of f(x) = x^T A x on the simplex, as in the problem statement. Fix a nonempty support S and let
T_S = {u : supp u in S, sum u = 0}. `classify` puts S in exactly one of five classes.

1. **`curved`**: A is not negative definite on T_S. Then no x with support S is a strict local maximiser. If x were one, the first
   derivative of f would vanish along every u in T_S, because x + tu stays in the simplex for small t of either sign. So
   f(x + tu) = f(x) + t^2 u^T A u, and some u != 0 has u^T A u >= 0, a contradiction.
   If S is `curved`, so is every superset of S, since T_S only grows. `census` uses this to skip supersets.
2. Otherwise f is strictly concave on the affine hull of the face and has a unique stationary point x there.
   **`outside`**: some coordinate x_i, i in S, is <= 0. Then no strict local maximiser has support S.
3. Now x is positive on S. All i in S earn the same payoff v = (Ax)_i. **`invaded`**: some j outside S has (Ax)_j > v. The derivative
   of f at x towards e_j is 2((Ax)_j - v) > 0, so x is not a local maximiser.
4. **`tie`**: no outside payoff exceeds v but one equals it. The program does not decide this case. It asserts that it never occurs.
5. **`ess`**: (Ax)_j < v for every j outside S. Then x is a strict local maximiser. A point near x is x + u + w with u in T_S and
   w = sum over j outside S of w_j (e_j - e_b), w_j >= 0, b in S. With g = v - max (Ax)_j > 0 and m = sum w_j, the linear part of the
   change of f is at most -2gm, and the quadratic part is u^T A u + 2 u^T A w + w^T A w <= -c|u|^2 + C m(|u| + m) for constants
   c > 0 and C. For |u| and m small enough the sum is negative unless u = w = 0.

Classes 1 to 5 cover all supports, and each support in class 5 carries exactly one ESS. With no ties, the number of supports in
class 5 **is** the number of ESSs. The program checks that the five class sizes add up to 2^n - 1.

## Arithmetic

Everything uses Python integers, so there is no rounding and no error term. With b = max S and basis e_i - e_b of T_S, the matrix of
-A on T_S is H_ij = A_ib + A_bj - A_ij - A_bb. Bareiss elimination without pivoting has the leading principal minors of H as
pivots, so "all pivots positive" is Sylvester's criterion for H positive definite. The stationary point solves H u = c with
c_i = A_ib - A_bb. The program computes det(H) u, which is integral by Cramer's rule, and asserts that every division is exact.
It also asserts that the payoffs on S are equal. `selftest` checks the classifier on games with known answers: a coordination
game, a game with one interior ESS, the clique game of K_{3,3} and a game made only of ties.

## How the games were found (not part of the proof)

Take A = R - M K^T K with M large. The maximisers of x^T A x are pushed to the slice P = {x >= 0, sum x = 1, Kx = 0}, and a
simple vertex of P gives an ESS when its Karush-Kuhn-Tucker multipliers are strictly positive. Large penalties of this kind
were already used on this problem (for example in PR #1278). In coordinates where R is the squared distance to a centre c, the
condition says that moving away from the vertex along any of its edges first brings the point closer to c. So we looked for
simple polytopes with n facets and many vertices, all of them local maxima of the distance to one point:

- start from random polytopes with a cyclic or dihedral symmetry, keeping one vertex per orbit;
- move across a wall where the polytope changes type (a bistellar flip of the dual sphere), then refit the coordinates with a
  Levenberg-Marquardt step so that all multipliers are positive again; accept or reject by annealing on the number of vertices;
- drop the symmetry and continue with single flips; round A to integers.

In both games shown, every vertex of the slice computed in floating point turned out to be an ESS of the integer game. The upper
bound theorem for polytopes limits this construction (77 vertices for n = 11, for example), but it does not bound U_n itself.

The floating-point search has no role in the certificate. The matrices come from random starts and do not use the matrices of
earlier submissions, which we read for the records in the table and for the penalty idea.
