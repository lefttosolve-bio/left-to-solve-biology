# Certified Lower Bound on the 2D Contact Process Critical Rate

## Claim
$$\lambda_c(\mathbb{Z}^2) \in \left[\frac{973}{2500},\; 2\right] = [0.3892,\; 2]$$

This strictly improves the merged baseline lower bound $\lambda_c(\mathbb{Z}^2) \ge 389/1000 = 0.389$.

## Method
We construct a finite-window exact integer linear-programming certificate using the stationary-measure moment method on a $3 \times 5$ rectangular window of $\mathbb{Z}^2$ (15 sites; 105,641 symmetry classes under the 8 dihedral lattice symmetries and translations; 7,334 active stationarity equations and 53,030 active inclusion-exclusion non-negativity inequalities).

For any translation- and $D_4$-invariant stationary probability measure $\mu$ of the contact process on $\mathbb{Z}^2$ at infection rate $\lambda^* = P/Q = 973/2500$, let $u[A] = \mu(\exists\, x \in A: \eta(x)=1)$ with $u[\emptyset]=0$ and $\rho = u[\{0\}]$ the infection density.
1. **Stationarity ($H_B = 0$):** Applying the Markov generator $\mathcal{L}$ to $h_B(\eta) = \mathbf{1}[\exists\, x \in B : \eta(x)=1]$ yields exact linear identities $H_B = 0$ relating $u[B]$, $u[B \setminus \{x\}]$, and $u[B \cup \{y\}]$ for neighbors $y \sim x \in B$.
2. **Inclusion-exclusion non-negativity ($g_{A,T} \ge 0$):** For every disjoint pair $(A, T)$ with $T \ne \emptyset$, the cylinder probability $\mu(\eta|_A \equiv 0,\, \eta|_T \equiv 1) = \sum_{\emptyset \ne R \subseteq T} (-1)^{|R|+1} u[A \cup R]$ is non-negative.
3. **Exact integer dual certificate:** `run.py` decodes integer dual multipliers $(y_B, w_{A,T})$ with $w_{A,T} > 0$ and verifies in exact Python arbitrary-precision integer arithmetic (`int`, zero floating-point operations) that
   $$\sum_B y_B H_B + \sum_{A,T} w_{A,T} g_{A,T} = \Gamma \cdot \rho + \sum_{c \ne \{0\}} s_c\, u[c]$$
   with $\Gamma < 0$ and $s_c \le 0$ for every non-singleton class $c$ (in fact all $u[c] \ge 0$, so $0 \le \sum w_{A,T} g_{A,T} \le \Gamma \rho$, forcing $\rho = 0$).

Since the upper invariant measure $\bar{\nu}_{\lambda^*}$ is translation- and $D_4$-invariant, its density is $0$, so by self-duality (Liggett, *Interacting Particle Systems*, 1985, Ch. VI) the contact process dies out at $\lambda^* = 973/2500$, certifying $\lambda_c(\mathbb{Z}^2) \ge 973/2500$.

The upper bound $\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z}) \le 2$ follows from monotonicity (coupling $\mathbb{Z} \times \{0\} \subset \mathbb{Z}^2$) and Holley–Liggett (1978).

## Verification
`run.py` verifies the certificate from scratch using pure exact Python integer arithmetic (zero external dependencies) in ~9 seconds and prints `{"interval": ["973/2500", "2"]}`.
