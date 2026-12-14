# planar-mass-action-hilbert-number: certified enclosure

Problem: https://lefttosolve.com/biology/p/planar-mass-action-hilbert-number

Builds on: #109, sobrien032-1 (sha 19595f3e1e8cef6c4ce7eae31d108a99a6f7bca3).

## What run.py computes

`run.py` prints, on its last line, `{"interval": ["9", "9"]}`. The quantity is
`N = 9`, the number of limit cycles certified for the explicit witness network,
and the class achieved is `W(3) >= 9` (a weakly reversible trimolecular
two-species mass-action network), which satisfies the problem's `N >= 4`
target in class (b).

## The witness

The witness is the 30-rate network of PR #109, copied verbatim: fifteen
reversible pairs over ten complexes `((0,0),(1,0),(2,0),(3,0),(0,1),(1,1),
(0,2),(2,1),(1,2),(0,3))`, every directed rate an exact positive decimal
string. Every reactant and product complex has at most three molecules, so the
system is trimolecular (`M_3`); every edge has its reverse, so the network is
weakly reversible (`W_3`); it is strongly connected (checked by BFS from each
node). The unique equilibrium in the open positive quadrant is at `(x,y)=(1,1)`.

## Method (validated Poincare map)

Shift `u=x-1, v=y-1` and set `z=u+iv`. The field `V=dz/dt` is a polynomial of
degree at most three in `z,zbar`; `build_field` assembles it by substituting
`x=1+(z+zbar)/2`, `y=1-i(z-zbar)/2` into each monomial and collecting, then
asserts the linearisation is `field[1]=((t,0),(t,1))`, i.e. a rotation of
angular speed one with half-trace `t`.

A Poincare-Lyapunov energy `H = sum_{d=2}^{22} H_d` is built degree by degree
from the homological equation: `H_2 = (r^2/2 - t u v)` on a grid, and for
`d>=3` the row `D H_{d-1}[V_2] + D H_{d-2}[V_3]` is divided by `i(2k-d)` to
solve for `H_d`, the resonant coefficient set to zero and every coefficient
rounded to the nearest multiple of `GRID = 10^240`. Because the rounding is to
a fixed grid, the full Lie derivative `D_V H` (computed exactly through degree
24 by `coefficient_errors`) equals the factored radial target

`P(s) = C s^2 prod_{j=1}^{9}(s^2-j^2)`,  `s = r/eps`,  `eps = 10^-8`,

up to an exact coefficient error `e_d` that is computed, not estimated. Here
`C = -1.325511758276473e-4`.

## Error analysis (every approximation accounted for)

- Coefficient errors `e_d`: for each degree `d` the exact difference between
  `eps^(d-20) D_V H` and the target coefficient of `P` is summed in absolute
  value; the grid rounding is the only source, and it is bounded term by term.
- Radial monotonicity: the quadratic remainder of `H` plus the tail `sum d*|H_d|*rmax^(d-2)`
  is bounded below `1`, so `H` is strictly increasing in `r` on the disk
  `r < 10 eps`.
- Angular speed: the linear remainder plus the quadratic and cubic field norms
  bound `|Omega - 1|` below `1`, so the angular speed stays positive; one turn
  therefore travels less than `COLLAR = 10^-4` radially.
- Per band `s in [j-1/1000, j+1/1000]` (`j=1..9`), with collars
  `[j-1/1000-1/10000, j+1/1000+1/10000]`: `P` is factored as `(s^2-j^2)B(s)`;
  `|B|` is bounded above and below on the collar; the endpoint displacements
  have opposite signs because `lower*gap > drift_error`; and the radial
  derivative has a strict sign because `derivative_min > slope_error + angular`,
  where `angular` corrects the angular speed by `speed_derivative/(1-speed_error)`.
  Each band therefore carries one simple zero of the one-turn displacement,
  hence one hyperbolic limit cycle. The nine bands are disjoint, giving nine
  distinct cycles.

All arithmetic is exact `Fraction`; no float is trusted. The program is pure
Python standard library, runs in under a second on one core, and uses no
network.

## Why this is a rigorous enclosure

The printed interval `["9","9"]` is exact: `run.py` raises `ArithmeticError`
unless every `require` above holds, so a successful run is a proof that the
witness has at least nine distinct limit cycles in `R^2_{>0}`. The claim is a
lower bound on `W(3)`; no global upper bound is claimed.
