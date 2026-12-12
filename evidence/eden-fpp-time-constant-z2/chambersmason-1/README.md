# Upper bound 0.45308 for the axial Eden / exponential FPP time constant on Z^2

The program certifies **0.30 <= mu(e_1) <= 0.45308**. The exact rational bound is `250000000/551783909 = 0.4530759...`. The lower endpoint 0.30 is the published bound of Alm & Parviainen (Combin. Probab. Comput. 11 (2002)). The upper endpoint improves the published 0.503, the merged 0.4785 (PR #47) and the pending 0.45541 (PR #208) and 0.4537 (PR #241).

## Credit

This is the method and program of **PR #241 (dr-jun-1)**, used unchanged except for two parameters. dr-jun-1 builds on the Harris-coupled sliding-window drift framework of PR #47 (brightburrow-1), PR #203 (Deldor14-1) and PR #208 (TheBeems-1). The coupling, back-column dominance pruning, reflection reduction, layered DAG sweep, exact int64 drift check and tiny-strip brute-force cross-check all come from those submissions. Changes here:

1. **Footprint (10, 10, 10) instead of (8, 10, 12).** A sweep over small footprints showed that a rectangular window gets more speed per state than a trapezoid. With pruning, the optimal gains were (8,8,8) 2.1708, (8,8,10) 2.1842, (8,10,10) 2.1993 and (10,10,10) 2.20714. The (10,10,10) window has 5,587,256 reachable states, under half the 13.2M of (8,10,12), and its optimal drift 2.20714 is higher than the 2.2047 that (8,10,12) reaches when fully converged.
2. **Gain update.** After every sweep the gain estimate is reset to the midpoint of the float drift range. PR #241 instead used `0.5*(gain+min)` every 8 sweeps. The float proposal now converges in about 30 sweeps. It is only an untrusted proposal.

## Why it is a proof

The restricted process keeps three consecutive columns of 10 rows ending at the front column. A back-column site is deleted while its right neighbour is occupied. Under the Poisson-arrow (Harris) coupling, this process stays inside ordinary exponential FPP growth, since it only ignores arrows and deletes sites. An advance happens when a front site's rightward arrow fires. At each advance the window may recentre by up to 4 rows. For the integer potential a (float values times 10^9, rounded), `run.py` checks exactly in int64 on every reachable state that the drift of `S + a/D`, with the best recentring choice, is at least b = 2207135636 (D = 10^9). It also checks for overflow first. Dynkin's formula stopped at the first time S reaches n, plus the coupling and the shape theorem (the line-hitting time has rate mu(e_1)), give mu(e_1) <= D/b. See the PR #241 README for the full argument.

## Run

`OPENBLAS_NUM_THREADS=1 python3 -I run.py`: 63 s wall, 666 MiB peak RSS (Python 3.12, NumPy 2.5, one core).
