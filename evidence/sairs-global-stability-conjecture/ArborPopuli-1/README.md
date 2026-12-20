# Certified global stability on a parameter box with beta_A > delta_I

## Result

The program certifies uniform global asymptotic stability of the endemic equilibrium of the SAIRS model on the 8-dimensional rational box

- mu, nu in [9/1000, 11/1000]
- gamma, delta_A in [99/1000, 101/1000]
- delta_I in [99/1000, 1/10]
- beta_A in [101/1000, 102/1000]
- alpha, beta_I in [9, 11]

Every coordinate interval has positive width, beta_A - delta_I in [1/1000, 3/1000] > 0 uniformly, and R0 > 57 uniformly (the code prints an exact rational enclosure of R0 with lower endpoint > 1). Thus this is a positive-volume box strictly beyond the published sufficient condition beta_A < delta_I.

## Method

We use the Li-Muldowney geometric criterion in the form of Theorem 13 of Ottaviano-Sensi-Sottile (2022). For the 4-dimensional system on the simplex, take the 4x4 third additive compound B = P_f P^{-1} + P J^[3] P^{-1} + mu I with the diagonal matrix

P = diag((3/2) R, I, A, S).

Write the four diagonal-weighted row sums of B as h_i = b_ii + sum_{j != i} |b_ij|. Direct computation of the third additive compound gives the rows (with r = 3/2, s = t = 1):

- h_1 <= H_1 + R'/R + r S'/S,
- h_2 <= H_2 + I'/I + (1/r) R'/R + A'/A,
- h_3 <= H_3 + A'/A + (1/r) R'/R + I'/I,
- h_4 <= H_4 + S'/S + (1/r) R'/R + A'/A,

where

- H_1 = (r-1)(beta_A + beta_I + nu) + beta_A - alpha - delta_A - delta_I - 2 mu,
- H_2 = H_3 = -nu - (1 - 1/r)(gamma + mu),
- H_4 = beta_A - delta_I - (1 - 1/r)(gamma + mu).

The inequalities follow from the exact ODE identities

gamma R/S = S'/S - mu/S + (beta_A A + beta_I I) + mu + nu,
(alpha A)/I = I'/I + delta_I + mu,
(delta_A A)/R <= R'/R + gamma + mu,
(delta_I I)/R <= R'/R + gamma + mu,
(beta_A A + beta_I I) S/A = A'/A + alpha + delta_A + mu,

and from S, A, I, R <= 1 on the simplex. All terms discarded while passing from the exact row sums to the displayed upper bounds are non-positive. The logarithmic derivative terms have zero long-time average on the compact absorbing set because every component stays bounded away from zero there.

On the box the exact rational interval arithmetic gives

- H_1 in [-6567/1000, -1423/400],
- H_2 = H_3 in [-29/600, -9/200],
- H_4 in [-109/3000, -33/1000],

so all four upper endpoints are strictly negative. This verifies condition (H4) uniformly for every parameter in the box and every point of the absorbing set. Theorem 13 then gives global asymptotic stability of the unique endemic equilibrium in the interior of the simplex.

The equilibrium itself is enclosed by exact rational interval arithmetic using the explicit elimination formulas: K = beta_A + alpha beta_I/(delta_I+mu), S* = (alpha + delta_A + mu)/K, A* = (1 - S*(1 + nu/(gamma+mu))) / (1 + alpha/(delta_I+mu) + (delta_A + delta_I alpha/(delta_I+mu))/(gamma+mu)), I* = alpha A*/(delta_I+mu), R* = (delta_A A* + delta_I I* + nu S*)/(gamma+mu). The code verifies K > 0, the denominator > 0 (which proves uniqueness of this solution), that all four coordinates are strictly in (0,1), and that their interval sum contains 1.

## Error analysis

All enclosures are computed with outward-rounded rational interval arithmetic over Python's `fractions.Fraction`; no floating-point numbers are used in the calculation. The only operations are additions, subtractions, multiplications and divisions of exact rationals, with interval division guarded by checking that the denominator interval is strictly positive. Therefore every printed endpoint is a rigorous rational bound, and every strict sign check is exact. No discretization or ODE integration is involved.

The certified object is the rational parameter box printed in the output. Its exact 8-dimensional volume is 1/15625000000000000, and the final JSON interval reports that exact positive volume (as a degenerate enclosure). The range [1/1000, 3/1000] of beta_A - delta_I is also printed in the first JSON line.
