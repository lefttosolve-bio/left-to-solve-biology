# Certified Lower Bound for the 2D Contact Process Critical Rate ($\lambda_c(\mathbb{Z}^2)$)

## Result

We prove rigorously in **100% exact arbitrary-precision integer arithmetic** (pure Python standard library, zero floating-point arithmetic) that the critical infection rate $\lambda_c(\mathbb{Z}^2)$ of the nearest-neighbour contact process on $\mathbb{Z}^2$ satisfies

$$\frac{1811}{5000} = 0.3622 \le \lambda_c(\mathbb{Z}^2) \le 2,$$

improving on the published lower bound $0.362$ of Cho (arXiv:2505.13609, 2025).

## Mathematical Proof

### 1. Invariant-Measure Linear-Programming Bootstrap on $B_2$

Let $\mu$ be any invariant probability measure of the contact process on $\mathbb{Z}^2$ at infection rate $\lambda = \frac{1811}{5000}$ (recovery rate $1$, infection rate $\lambda n_i$). Because the generator $\mathcal{L}$ commutes with all lattice translations and with the 8-element dihedral symmetry group $D_4$ of $\mathbb{Z}^2$, the upper invariant measure $\bar\nu_\lambda$ is both translation-invariant and $D_4$-invariant, and $\lambda < \lambda_c(\mathbb{Z}^2)$ whenever $\bar\nu_\lambda$ has zero infection density $\rho = \mathbb{E}_{\bar\nu_\lambda}[\sigma_{(0,0)}] = 0$.

Consider the 13-site $L_1$-ball window
$$B_2 = \{(x, y) \in \mathbb{Z}^2 : |x| + |y| \le 2\}$$
and its 5-site interior $B_1 = \{(0,0), (\pm 1, 0), (0, \pm 1)\}$. Every nearest neighbour of every site in $B_1$ lies inside $B_2$. For any subset $S \subseteq B_2$, let $f_S(\sigma) = \prod_{i \in S} \sigma_i$ be the indicator that all sites in $S$ are infected. Under any translation-invariant, $D_4$-invariant invariant measure $\mu$:

1. **Translation invariance:** For every shift $v \in \{(1,0), (1,1)\}$ and every nonempty $S \subseteq B_2$ with $S + v \subseteq B_2$,
   $$\mathbb{E}_\mu\big[f_S - f_{S+v}\big] = 0.$$
2. **Stationarity ($\mathbb{E}_\mu[\mathcal{L} f_S] = 0$):** For every nonempty $S \subseteq B_1$,
   $$(\mathcal{L} f_S)(\sigma) = -|S| f_S(\sigma) + \lambda \sum_{i \in S} (1 - \sigma_i) n_i(\sigma) f_{S \setminus \{i\}}(\sigma)$$
   depends only on $\sigma|_{B_2}$ and satisfies $\mathbb{E}_\mu[\mathcal{L} f_S] = 0$.

### 2. Exact Integer Dual Certificate

Let $g(\sigma) = \sum_{j} y_j c_j(\sigma)$ be a finite rational linear combination of the zero-mean translation-invariance and stationarity functions above (with rational weights $y_j = w_j / 10^6$, $w_j \in \mathbb{Z}$), and let $\bar g(\sigma) = \frac{1}{|D_4 \sigma|} \sum_{\tau \in D_4 \sigma} g(\tau)$ be its $D_4$-orbit average. Since $\mu$ is $D_4$-invariant, $\mathbb{E}_\mu[\bar g] = \mathbb{E}_\mu[g] = 0$.

If $\bar g(\sigma) \ge \sigma_{(0,0)}$ for every configuration $\sigma \in \{0, 1\}^{13}$ (equivalently, for all $1{,}236$ $D_4$-orbits of $\{0, 1\}^{13}$), then
$$0 = \mathbb{E}_\mu[\bar g] \ge \mathbb{E}_\mu[\sigma_{(0,0)}] = \rho \ge 0 \implies \rho = 0,$$
proving that the only translation-invariant invariant measure at $\lambda = 1811/5000$ is the all-healthy state $\delta_0$, hence $\lambda_c(\mathbb{Z}^2) \ge 1811/5000 = 0.3622$.

`run.py` embeds the 479 nonzero integer dual weights (448 translation-invariance + 31 stationarity), rebuilds every constraint symbolically from the geometry of $B_2$, verifies that every translation-invariance pair is a valid shift inside $B_2$, and checks the cleared-denominator exact integer inequality
$$5000 \cdot (L_{\mathrm{TI}} + L_{\mathrm{death}}) + 1811 \cdot L_{\mathrm{birth}} \ge |D_4 \sigma| \cdot 10^6 \cdot 5000 \cdot \sigma_{(0,0)}$$
on **all $1{,}236$ $D_4$-orbits** in exact Python integer arithmetic.

The upper endpoint $2$ follows from $\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z}) \le 2$ (Liggett, *Ann. Probab.* 23 (1995), 697–723).

## Runtime and Resources

`run.py` uses only the Python 3.12 standard library (`json`, `fractions`) and verifies all $2^{13} = 8{,}192$ configurations in ~0.5 seconds on a single CPU core.
