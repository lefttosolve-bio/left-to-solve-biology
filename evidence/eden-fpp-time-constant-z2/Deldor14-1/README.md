# Upper bound for the axial Eden time constant

For i.i.d. mean-one exponential passage times on the edges of the square lattice, the axial time constant satisfies **0.30 ≤ μ(e₁) ≤ 0.457**. The lower endpoint is the published bound of Alm and Parviainen (Combin. Probab. Comput. 11, 2002). The upper endpoint is proved by the program. It improves both that paper's upper bound 0.503 and the open three-column certificate 0.458225 obtained on window widths (4, 6, 8, 10).

## The slowed process

Let the infected set grow by the Richardson dynamics of exponential first-passage percolation: an uninfected vertex with k infected orthogonal neighbours is infected at rate k. The program keeps only a window of three consecutive columns. The front column stores 10 vertical sites and each of the two columns behind it stores the centred 8. Occupied sites that fall outside this window are forgotten. Forgetting an infected site deletes clocks, so this process reaches a large horizontal coordinate no sooner than the true infection. Its speed is therefore a lower bound on the true axial speed, and the reciprocal is an upper bound on μ(e₁).

States are the occupation bits of the window, up to reflection in the vertical coordinate. An internal transition fills an empty stored site at a rate equal to its number of stored infected neighbours. An advance transition is the rate-1 edge from an occupied front site to the site immediately on its right. Taking it shifts the window forward by one column, drops the oldest column, and recentres vertically by at most one row. Recentring is a choice of which boundary sites to keep. The certificate uses, at each advance, the recentring whose destination has the largest potential; every other feasible shift of size at most 1 is available to that choice. The horizontal progress S increases by 1 on each advance and on no internal transition.

## The drift certificate

Relative value iteration produces a potential V on the finite state space. The program rounds V to an integer multiple of 10⁻⁹ and recomputes the generator in int64 arithmetic. The checked inequality is

L(S+V)(x) = Σ_e rate(e) (reward(e) + V(y) − V(x)) ≥ ε

at every state x, with reward 1 on advances and 0 on internal jumps. The minimum ε is strictly positive. Because V is bounded, E[S(t)] ≥ ε t − 2‖V‖∞, so liminf S(t)/t ≥ ε. Let τ_n be the first time S reaches n. Then E[τ_n] ≤ (n + 2‖V‖∞)/ε, so the window's column coordinate grows at speed at least ε.

Couple the window to the true infection by using the same exponential clocks and ignoring every edge the window has forgotten. The window's infected set stays inside the true infected set, so its rightmost column is never ahead of the true infection. The true passage time to the vertical line x = n is therefore at most τ_n. That line-hitting time has growth rate μ(e₁): the asymptotic shape is symmetric across the horizontal axis, so its rightmost point lies on the axis. Hence μ(e₁) ≤ 1/ε. The run accepts the potential only when 1/ε ≤ 0.457.

The arithmetic check rejects a non-finite potential, a potential of absolute value at least 1024, or an integer product that could overflow int64. The final comparison of 1/ε with 0.457 is an exact rational comparison.
