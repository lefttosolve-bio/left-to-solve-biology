# Rigorous Upper Bound `mu <= 4681/10000 = 0.4681` for Exponential First-Passage Percolation on `Z^2` (2D Eden Speed)

This submission rigorously certifies that the axis time constant $\mu(e_1) = \lim_{n\to\infty} T(0, n e_1)/n$ of i.i.d. $\mathrm{Exp}(1)$ first-passage percolation on $\mathbb{Z}^2$ (equivalently $1/\mu$ is the axis speed of the 2D Eden / Richardson growth model) satisfies
$$\mu(e_1) \le \frac{4681}{10000} = 0.4681 \qquad (\text{exact certificate } \mu \le 0.468015\dots).$$
This beats both the published Alm & Parviainen (2002) upper bound `0.503` (by `-0.0349`) and the current merged upper bound record `0.4785` (`brightburrow-1`, PR #47) by **`-0.0104`** (improving the certified speed lower bound from `2.090` to `2.136+`). The lower endpoint `3/10 = 0.30` in `claim.json` is the published rigorous lower bound of Alm & Parviainen (2002), not recomputed here.

## Mathematical Construction: Vertically-Sliding 3-Column Coupled Eden CTMC (`SlideD3`)

Previous finite-strip upper bounds (e.g. `brightburrow-1`, fixed strip $W=8, D=3$) suffer from fixed vertical boundary walls at $y=0$ and $y=W-1$. Instead, we couple directly to the **full** lattice $\mathbb{Z}^2$ via a vertically-sliding 3-column window centered at $(x_{\max}(t), y_0(t))$ with half-width $R = 4$ ($W = 9$ rows) on all three columns (with the back column strictly read-only):
- **Front column $m_2$:** infected subset of $\{x_{\max}(t)\} \times [y_0(t) - R, y_0(t) + R]$ (center site $(x_{\max}(t), y_0(t))$ always infected).
- **Middle column $m_1$:** infected subset of $\{x_{\max}(t) - 1\} \times [y_0(t) - R, y_0(t) + R]$.
- **Read-only back column $m_0$:** infected subset of $\{x_{\max}(t) - 2\} \times [y_0(t) - R, y_0(t) + R]$ with $m_0 \cap m_1 = \emptyset$ (any site in $m_0$ whose right neighbor is already infected in $m_1$ is forgotten).

### Transitions
1. **Internal infections into $m_1$ (drift 0):** each uninfected site $(x_{\max}-1, y)$ in $m_1$ is infected at rate equal to the number of its infected 4-neighbors among $m_0, m_1, m_2$.
2. **Internal infections into $m_2$ (drift 0):** each uninfected site $(x_{\max}, y)$ in $m_2$ is infected at rate equal to the number of its infected 4-neighbors among $m_1, m_2$.
3. **Front advance from $m_2$ (drift +1):** each infected site $(x_{\max}, y_0 + \Delta y)$ in $m_2$ fires its rightward edge to $(x_{\max}+1, y_0 + \Delta y)$ at rate $1$, advancing $x_{\max} \to x_{\max}+1$, re-centering $y_0' = y_0 + \Delta y$, shifting $m_2$ into $m_1$ (dropping sites outside $[y_0'-R, y_0'+R]$), shifting $m_1$ into $m_0$ (masked to $[y_0'-R_0, y_0'+R_0] \setminus m_1'$), and initializing $m_2' = \{y_0'\}$.
4. **No infections into $m_0$:** the back column $m_0$ is strictly read-only.

### Proof of Monotone One-Use Coupling (`I_coupled(t) subset I_{Z^2}(t)`)
Trace any fixed column $x \in \mathbb{Z}$ across its three epochs:
1. **Epoch 1 ($x_{\max} = x$, column $x$ is $m_2$, fixed center $c_x$):** column $x$ starts with only $(x, c_x)$ infected; bits in $m_2$ only flip $0 \to 1$. No edge targeting $(x, y)$ fires twice.
2. **Epoch 2 ($x_{\max} = x+1$, column $x$ is $m_1$, fixed center $c_{x+1}$):** at the shift $t_{x+1}$, every site of column $x$ inside $[c_{x+1}-R, c_{x+1}+R]$ that was infected in Epoch 1 is retained with bit $1$; only sites *outside* $[c_{x+1}-R, c_{x+1}+R]$ are dropped. Because $c_{x+1}$ remains fixed throughout Epoch 2, no dropped site can ever re-enter $[c_{x+1}-R, c_{x+1}+R]$. Hence any bit-$0$ site $(x, y)$ in $m_1$ has never been infected before, so none of its incident edges has ever fired before (any previously watched unfired edge retains an i.i.d. $\mathrm{Exp}(1)$ residual time by memorylessness).
3. **Epoch 3 ($x_{\max} = x+2$, column $x$ is $m_0$, read-only):** $m_0$ receives zero infections and only fires rightward edges $\{(x, y), (x+1, y)\}$ into bit-$0$ sites of column $x+1$ (which is in Epoch 2, hence never infected before).
4. **Epoch 4 ($x_{\max} \ge x+3$):** column $x$ leaves the window forever.

Thus every edge of $\mathbb{Z}^2$ is used at most once and $I_{\text{coupled}}(t) \subseteq I_{\mathbb{Z}^2}(t)$ sample-path-wise.

### Proof that `mu(e_1) <= SCALE / N_min`
Let $\tau_n = \inf\{t : x_{\max}(t) = n\}$ and $Y_n = y_0(\tau_n)$. Since $(n, Y_n) \in I_{\mathbb{Z}^2}(\tau_n)$, $T_{\mathbb{Z}^2}((0,0),(n,Y_n)) \le \tau_n$. At the stopping time $\tau_n$, no vertical edge in column $n$ has ever been accessed by the coupled process, so the column-$n$ vertical edge weights are independent of $(\tau_n, Y_n)$ and
$$\mathbb{E}[T_{\mathbb{Z}^2}((0,0), (n, 0))] \le \mathbb{E}[\tau_n] + \mathbb{E}[|Y_n|].$$
Because the finite-state CTMC is irreducible and symmetric under vertical reflection $y \leftrightarrow -y$ (starting from the reflection-symmetric state $(0, 0, \{R\})$), the stationary mean vertical shift is $\mathbb{E}_\pi[\Delta y] = 0$, so by the ergodic theorem $Y_n / n \to 0$ a.s. and (since $|Y_n/n| \le R$) $\mathbb{E}[|Y_n|]/n \to 0$ by dominated convergence.

Using reflection symmetry ($296{,}521$ reachable states), `run.py` computes a bounded integer potential $V \in \mathbb{Z}^{296521}$ ($\mathrm{SCALE} = 10^9$), checks an explicit `int64` overflow bound, and verifies in **exact `int64` arithmetic** that for every state $s$:
$$d(s)\cdot\mathrm{SCALE} + \sum_{s'\neq s} q(s \to s')(V(s') - V(s)) \ge N_{\min} > 0.$$
By Dynkin's formula and optional stopping at $\tau_n \wedge T \to \tau_n$, $n = \mathbb{E}[x_{\max}(\tau_n)] \ge (N_{\min}/\mathrm{SCALE})\mathbb{E}[\tau_n] - O(1)$, so $\limsup_{n\to\infty} \mathbb{E}[\tau_n]/n \le \mathrm{SCALE}/N_{\min}$. Combining with $\mathbb{E}[|Y_n|]/n \to 0$ gives $\mu(e_1) \le \mathrm{SCALE}/N_{\min} \le 4681/10000 = 0.4681$.
