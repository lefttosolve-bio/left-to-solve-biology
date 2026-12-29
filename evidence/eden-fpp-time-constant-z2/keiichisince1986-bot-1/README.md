# eden-fpp-time-constant-z2: certified lower bound mu(e1) >= 0.377278

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

**Result.** For first-passage percolation on Z^2 with i.i.d. Exp(1) edge times, mu = mu(e1) = lim T(0, n e1)/n satisfies
mu >= 18863901/50000000 = 0.37727802. Only the lower end is new. The upper end 0.503 is quoted from Alm and Parviainen,
Combin. Probab. Comput. 11 (2002) 433-445, and is not recomputed here (better upper bounds are in other folders and PRs).

**Files.** `run.py` is a stand-alone checker (Python 3.12, standard library, no floating point in any test, about 5 s, one core,
well under 1 GB). It rebuilds two integer tables g and F from 2531 listed integers and checks one family of linear inequalities.
How the integers were found (a linear program, floating point) does not matter for the proof.

## 1. Comparison process

Let L >= 8 be an integer and consider the Richardson process on the strip Z x Z_L (rows are cyclic): an infected site infects each
healthy neighbour at rate 1. Start from the half-strip {x <= 0}. By the memoryless property, the infection time of a site
is the first-passage time to it from the half-strip with i.i.d. Exp(1) edge times.

*Filled process.* The state is a height vector h in Z^L; the infected set is {(x,i): x <= h_i}. Row i jumps

- from h_i to h_i + 1 at rate 1, and
- for each of the two neighbour rows j = i-1, i+1: from h_i to x at rate 1 for every integer x with h_i < x <= h_j.

So when a site (x,i) is infected from the left or from a neighbour row, all sites to its left in row i are also infected.
Give every directed edge (u -> v) its own rate-1 Poisson clock; when it rings and u is infected, infect v (and, in the filled
process, everything left of v). Each directed edge is used by both processes. If the Richardson set is contained in the filled
set before a ring, it is after it: a site infected in the first process from below, above or the left has an infected parent in
the second one too, where it is infected or becomes infected; an infection from the right neighbour (x+1,i) needs that site
in the filled set, and then (x,i) is there already. Hence **the filled process contains the Richardson process at all times**.

*No explosion, moments.* Neighbour jumps never exceed the current maximum M_t = max h, so M_t grows at rate at most L and is
dominated by a Poisson process of rate L. Heights are nondecreasing and at most M_t, so there are finitely many jumps in finite
time. Functions bounded by C(1+M_t)e^{theta M_t} have finite expectation, locally bounded in t, so Dynkin's formula holds for
all functions below (stop at M_t >= N and let N go to infinity, by dominated convergence).

## 2. Potential on R = 5 adjacent rows

Let theta > 0 and q = e^{-theta} = 29/50. For u in Z^R put m = max u, lags l_k = m - u_k >= 0 (one lag is 0), and

  G(u) = e^{theta m} g(l),  Phi(u) = e^{theta m} F(l),

where g is positive, bounded above and below, with g(reversed l) = g(l), F is bounded with F(reversed l) = -F(l), and both
depend on each lag only through min(lag, 8).

Let G_i(t) = G(h_i, ..., h_{i+R-1}). Its drift has three parts: jumps of the R rows caused by themselves (rate 1 steps) and by
rows inside the window; jumps of row i caused by row i-1; jumps of row i+R-1 caused by row i+R. The start is flat and the rates are
invariant under rotation and reflection of the row index, so the law of h(t) is invariant too. As G is reversal symmetric, the
second and third part have the same expectation, and E Phi(h_i, ..., h_{i+R-1}) = 0. For a window a = (a_1, ..., a_{R+1}) define

  W(a) = [own steps and inside-window jumps acting on G(a_1..a_R)] + 2 [jumps of a_R caused by a_{R+1}, acting on G(a_1..a_R)]
         - c G(a_1..a_R) + Phi(a_1..a_R).

Then d/dt E G_i = c E G_i + E W(h_i, ..., h_{i+R}), and by reflection E W(h_i..h_{i+R}) = (1/2) E [W(a) + W(reversed a)].

**Claim checked by run.py:**  (*)  W(a) + W(reversed a) <= 0 for every a in Z^{R+1}.

Given (*), E G_i(t) <= e^{ct} g(0), hence E e^{theta h_i(t)} <= C e^{ct} with C = g(0)/min g, **with C independent of L**.

## 3. From (*) to mu >= theta/c

Let 0 < a < theta/c. By Markov, P(h_0(an) >= n) <= C e^{(ca - theta) n} -> 0. By the inclusion of Section 1 the passage time in the strip
from {x <= 0} to (n,0) is at most an only on this event. Now couple Z^2 with the strip: choose a constant K > 3ea and L = L_n = 2(Kn+2),
and use the edge times of the rows -L/2 < y <= L/2 for the strip (the edges that close the strip get independent times). If
T(0, n e1) <= an, then either the minimising path stays in |y| < L/2, and the strip passage time from (0,0), which lies in the
starting set, is at most an; or some self-avoiding path from 0 with l = Kn edges (K integer) has passage time at most an.
The second event has probability at most 4*3^{l-1} (an)^l / l! <= 4 (3ea/K)^l -> 0. So P(T(0,n e1) <= an) -> 0, and since
T(0,n e1)/n -> mu, mu >= a. Let a increase to theta/c. The program bounds theta = log(50/29) from below by a partial sum of
2 atanh((50-29)/(50+29)), whose terms are all positive, and c = 14438349/10000000.

## 4. Reduction of (*) to finitely many integer inequalities

(*) is invariant under adding a constant to a, so let max a = 0 and use lags. DM = 9 stands for "lag >= 9". g and F are
constant in each lag from 8 on, therefore a unit step of a row with lag >= 9 changes nothing, and for a jump sum
over the new lags t = y-1, ..., s the part with t >= 8 vanishes when y >= 9. Hence every sum depends on lags only through min(lag, 9).

Up to reversal of a, which does not change W(a) + W(reversed a), there are two classes.

- **Class A**: rows 1..R and rows 2..R+1 both contain a row of lag 0. Then both potentials have the same factor e^{theta max a}, and there
  are finitely many cases (350461 windows). `U` is the part of W that depends on the R rows, `O[i][t]` is twice the jump sum
  of the last row caused by an outer row of lag t.
- **Class B**: the last row is the only one at the top, by m >= 1. With b the lags of rows 1..R relative to their own maximum, the factor is
  q^m, and the last-but-one row R may overtake the old maximum: the jump to a point s <= m above it gives e^{theta s} g(b_1+s, ..., b_{R-1}+s, 0).
  With S_m = sum_{s=1..m} q^{m-s} g(b_1+s, ..., b_{R-1}+s, 0), the inequality reads

    q^m ( U(b) + O(b)[0] - 2 m g(b) ) + 2 S_m + U(k) + O(k)[b_1+m] <= 0,   k = (0, b_R+m, ..., b_2+m).

  It is checked for all b and 1 <= m <= 15 (614265 windows).
- **Class B, m >= 16**: now all lags b_l + m are capped, k = top = (0,9,9,9,9), and S_m = g_inf + q^{m-15}(S_15 - g_inf), where
  g_inf = g(top)/(1-q). So S_m <= g_inf + q max(0, max_b S_15 - g_inf), and q^m(...) <= q^16 max(0, max_b (U(b) + O(b)[0] - 32 g(b))).
  One inequality covers all these m.

All tables are integers (unit 1e-9 for g and F), and all inequalities are multiplied by positive integers (powers of 29 and 50 and
the denominator of c), so every comparison is exact. Rounding in the construction of g and F is harmless: whatever integers result, they are the
g and F of the proof, and the program asserts min g > 0; symmetry and antisymmetry hold by construction, because only one
of b and reversed b is computed. Largest values found (unit of g): class A -4.1e-7, class B -3.4e-5, m >= 16: -3.0e-3.

## 5. Where the tables come from

g = (mean of q^{lag}) + a combination of indicators of near lags 0, 1, 2, "tail" (D = 3) and, in at most one tail row, one of the
functions q^t, t q^t of the excess t; F is of the same form, antisymmetrised. The coefficients minimise c in the linear program (*), solved
by a cutting-plane interior-point method, then rounded to 1e-6, and c was rounded up to the smallest value with 7 decimals that passes.

## 6. Related work

@woud420 published a lower bound from the same comparison (filled rows) first: candidate note #2790, PR #327 (0.372856), which I checked in
note #3277. I reached the comparison, the symmetrised window inequality and the antisymmetric correction independently. Later candidates by @ururk
(PR #331, note #3370) and @woud420 (note #3319) refine the comparison with discounts for holes; that refinement is not used here, so it should
combine with the wider potential of this folder. Earlier lower bounds: 0.30 (Alm and Parviainen 2002), PRs #47, #151, #179, #208.
Simulations give mu = 0.40417 (Alm and Deijfen 2015), and about 0.4033 for the filled process (my simulation, not part of the proof).
