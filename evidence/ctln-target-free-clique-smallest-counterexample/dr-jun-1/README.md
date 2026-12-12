# Exact uniform 2D open-square minimality of the CTLN counterexample around standard parameters: $n_{\min}(\varepsilon, \delta) = 9$ on $|s - 3|, |t - 3| \le 1/16384$

Problem: https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample

**Claim (`claim.json` is `["9", "9"]`).** Write $s = \frac{1}{\varepsilon} - 1$ and $t = 1 + \frac{\delta}{\varepsilon}$, so that the standard CTLN parameter point $(\varepsilon, \delta) = (\frac{1}{4}, \frac{1}{2})$ corresponds to $(s, t) = (3, 3)$, and define the closed 2D parameter square
$$B_\rho := \big\{(s, t) \in \mathbb{R}^2 : |s - 3| \le \rho,\; |t - 3| \le \rho\big\}, \qquad \rho = \frac{1}{16384}.$$
Every $(s, t) \in B_\rho$ lies strictly inside the legal CTLN parameter region $\delta > 0$, $0 < \varepsilon < \frac{\delta}{1 + \delta}$ (indeed, this holds on the larger square $B_{1/448}$). We certify **both** sides of the minimal counterexample size uniformly across the entire 2D square $B_\rho$:
1. **Existence ($n = 9$):** The 9-neuron non-clique digraph with missing-arc row masks `(160, 24, 290, 128, 320, 130, 10, 272, 10)` (PR #54 / PR #124) has a strictly positive, Hurwitz-stable full-support fixed point at **every** $(s, t) \in B_{1/448} \supset B_\rho$.
2. **Uniform non-existence ($2 \le n \le 8$):** **No** loopless non-clique digraph on $2 \le n \le 8$ vertices has a strictly positive, Hurwitz-stable full-support fixed point at **any** $(s, t) \in B_\rho$.

Hence the minimal counterexample size satisfies **$n_{\min}(\varepsilon, \delta) = 9$ uniformly everywhere on the 2D closed square $|s - 3|, |t - 3| \le 1/16384$** around $(\frac{1}{4}, \frac{1}{2})$.

This strictly strengthens prior standard-parameter contributions:
- PR #54 (`jaykobdetar-1`) exhibited the 9-neuron counterexample at the single point $(1/4, 1/2)$.
- PR #124 (`woud420-4`) proved existence of counterexamples of every order $n \ge 9$ on $B_{1/448}$, without excluding $n \le 8$ on any 2D neighborhood.
- PR #138 (`woud420-5`) and PR #222 (`CleitinBala-3`) proved $n_{\min}(1/4, 1/2) = 9$ at the single point $(s, t) = (3, 3)$ (and desk candidate `#1007` along a 1D ray).
- Here we prove **structural stability (local constancy) of $n_{\min}(\varepsilon, \delta) = 9$ over a full 2D open neighborhood** around $(1/4, 1/2)$ in $(\varepsilon, \delta)$ space.

---

## Mathematical Reductions & Soundness

For a loopless $n$-vertex digraph with missing-arc binary matrix $N$ ($N_{ii} = 0$, $N_{ij} = 1$ iff $j \not\to i$), rescaling the CTLN fixed-point matrix by $1/\varepsilon$ gives
$$A(s, t) := I + s J + t N,$$
where $J = \mathbf{1}\mathbf{1}^T$. A full-support fixed point $x^* > 0$ exists and is linearly stable iff $A(s, t) x^* = c \mathbf{1}$ has a strictly positive solution $x^* > 0$ and every eigenvalue of $A(s, t)$ has strictly positive real part (equivalently, $\det(\lambda I + A(s, t)) = \sum_{k=0}^n c_k(s, t) \lambda^{n-k}$ is strictly Hurwitz).

### 1. Exact Combinatorial Reductions (Valid for ALL $t \ge 1$)
- **Zero-row isolation:** If row $j$ of $N$ is zero, $(A x)_j = x_j + s \sum x_m = (A x)_i = x_i + s \sum x_m + t \sum N_{im} x_m$ gives $x_j - x_i = t \sum N_{im} x_m$. If $N_{ij} = 1$, then $(1 - t) x_j \ge x_i > 0$, impossible for $t \ge 1$. Thus every zero row is an isolated vertex of $N$, leaving a core of size $k \in \{2, \dots, n\}$ where every row has degree $\ge 1$.
- **Row-dominance pruning:** If $N_{ij} = 1$, $N_{ji} = 0$, and $N_{jm} \le N_{im}$ for all $m \notin \{i, j\}$, subtracting equation $j$ from equation $i$ gives $x_i + (t - 1) x_j + t \sum_{m \notin \{i, j\}} (N_{im} - N_{jm}) x_m = 0$, impossible for $x > 0$ and $t \ge 1$. Hence the exact compatibility and symmetry-breaking tables of PR #222 remain bit-for-bit valid everywhere on $B_\rho$.

### 2. Exact 1D Parameter Reductions
- **Equilibrium positivity depends ONLY on $t$:** Since $(I + s J + t N) x = \theta \mathbf{1}$ with $x > 0, \theta > 0, t > 0, N_{ij} \ge 0$, every row $i$ satisfies $\theta - s \sum_j x_j = x_i + t \sum_j N_{ij} x_j > 0$ strictly. Dividing by this positive scalar shows $(I + t N) x = c \mathbf{1}$ ($c > 0$), so a positive solution $x^* > 0$ exists iff $y(t) := (I + t N)^{-1} \mathbf{1}$ exists and has all coordinates strictly positive, i.e. $d(t) p_i(t) > 0$ for all $i$, where $d(t) = \det(I + t N)$ and $p_i(t) = [\operatorname{adj}(I + t N)\mathbf{1}]_i$.
- **Exact 1D Hurwitz reduction (both directions):** Eigenvalues of $A(s, t)$ satisfy $\lambda(A(s, t)) = 1 + t \cdot \lambda(\sigma J + N)$ where $\sigma = s / t$.
  - **Sufficiency (for $n = 9$):** On $B_\rho$, $1/t \ge 1/t_{\max}$ ($t_{\max} = 3 + \rho$), so Hurwitz stability of $A(s', t_{\max})$ for all $s' \in [3 - \rho, (3 + \rho)^2 / (3 - \rho)]$ implies Hurwitz stability of $A(s, t)$ at every $(s, t) \in B_\rho$.
  - **Necessity (for $n \le 8$):** On $B_\rho$, $1/t \le 1/t_{\min}$ ($t_{\min} = 3 - \rho$), so if $A(s, t)$ is Hurwitz at *any* $(s, t) \in B_\rho$, then $A(s', t_{\min})$ MUST be Hurwitz at $s' = t_{\min} s / t \in [s_{\mathrm{lo}}, s_{\mathrm{hi}}] := [(3 - \rho)^2 / (3 + \rho), \, 3 + \rho]$. Moreover, by the Matrix Determinant Lemma,
    $$c_k(s', t_{\min}) = \alpha_k + s' \beta_k$$
    is **strictly affine in $s'$** at fixed $t_{\min}$, so every Hurwitz determinant $H_h(s')$ is a univariate polynomial in $s'$ of degree $\le h$!

### 3. Exact $\operatorname{tr}(N) = 0$ Cauchy Bound & Exact Rational Exclusion of $n = 8, \mathrm{cost} \ge 19$
Writing $b_m = e_m(J + N)$ and $u_m = e_m(N)$, the Matrix Determinant Lemma gives the exact identity
$$c_k(s', t_{\min}) = \binom{8}{k} + \sum_{m=1}^k \binom{8 - m}{k - m} t_{\min}^{m - 1} \Big[ s' b_m + (t_{\min} - s') u_m \Big].$$
For any $8 \times 8$ loopless binary matrix $N$ with $E = \mathrm{arcs} \le \mathrm{cost} = \mathrm{arcs} + rp$:
- $u_0 = 1$, $u_1 = \operatorname{tr}(N) = 0$, and $|u_2| = rp \le \lfloor \mathrm{cost} / 3 \rfloor$ (since $2 \cdot rp \le \mathrm{arcs}$).
- Let $\lambda_1, \dots, \lambda_8 \in \mathbb{C}$ be the eigenvalues of $N$. By Schur's inequality $\sum |\lambda_i|^2 \le \|N\|_F^2 = E \le \mathrm{cost}$, and $\sum \lambda_i = \operatorname{tr}(N) = 0$. Applying Cauchy's integral formula to $\prod_{i=1}^8 (1 + z \lambda_i)$ on $|z| = R$ and AM-GM to $|1 + z \lambda_i|^2 = 1 + 2 \operatorname{Re}(z \lambda_i) + R^2 |\lambda_i|^2$ (where the linear terms sum to zero!) gives
  $$|u_m| \le \min_{R > 0} \frac{(1 + R^2 \mathrm{cost} / 8)^4}{R^m} = \left(\frac{\mathrm{cost}}{8}\right)^{m/2} \frac{8^4}{m^{m/2} (8 - m)^{(8 - m)/2}} \qquad (3 \le m \le 7), \qquad |u_8| \le \left(\frac{\mathrm{cost}}{8}\right)^4.$$
`run.py` verifies exact integer upper bounds $U_m$ via exact integer squaring, proves $c_2(s', t_{\min}) < 0$ for all $\mathrm{cost} \ge 22$, and excludes every integer tuple $(b_3, \dots, b_8)$ for $\mathrm{cost} \in \{19, 20, 21\}$ in exact `Fraction` arithmetic via two exact certificates:
- **Exact rational Rump Perron-Frobenius certificate:** proves $\det(H_h^{\mathrm{mid}}) < 0$ and $(|(H_h^{\mathrm{mid}})^{-1}| H_h^{\mathrm{rad}}) v < v$ componentwise for an explicit positive integer vector $v > 0$, certifying $\det(H_h) < 0$ everywhere on the box.
- **Exact rational Rouché disk certificate:** for an explicit rational Gaussian center $z_0 = u_0 + i v_0$ ($u_0 > 0$) and rational radius $0 < r < u_0$ (so $\overline{D}(z_0, r) \subset \{\operatorname{Re}(z) > 0\}$), proves $\underline{a}_m r^m > \sum_{j \ne m} \bar{a}_j r^j + \sum_{k=1}^8 c_k^{\mathrm{rad}} \bar{z}^{8 - k}$ in exact `Fraction` arithmetic, certifying at least $m \ge 1$ unstable roots in $\operatorname{Re}(z) > 0$ for every polynomial in the box.

### 4. Exhaustive Enumeration ($2 \le n \le 7$ and $n = 8, \mathrm{cost} \le 18$)
- All reduced digraphs are enumerated exhaustively in vectorized `numpy` batches (`n = 2..6` via exact Faddeev-LeVerrier, `n = 7` with $\mathrm{cost} \le 16$, and `n = 8` with $\mathrm{cost} \le 18$), computing exact integer characteristic coefficients $c_k(3, 3)$ and exact integer radius bounds $r_k / S$ ($S = 1024$) satisfying $|c_k(s', t_{\min}) - c_k(3, 3)| \le r_k / S$ for all $s' \in [s_{\mathrm{lo}}, s_{\mathrm{hi}}]$.
- Surviving batches pass two overflow-guarded **100% exact integer Krawczyk/Rump certificates** (using float inverses solely as untrusted proposers, rounded to exact integers $Y$):
  1. **Exact integer Krawczyk/Rump Hurwitz certificate:** verifies $(S |M I - Y H_h| + |Y| R_h) v < S M v$ strictly in exact `int64` (proving $H_h + \Delta$ is nonsingular everywhere on the box) and confirms $\det(H_h(3, 3)) < 0$ via exact fraction-free Bareiss integer elimination.
  2. **Exact integer Krawczyk equilibrium non-positivity certificate:** for $A(t) = I + t N = A_0 + \delta_t N$ ($|\delta_t| \le 1/Q, Q = 16384$), computes $E = |M I - Y A_0|$, $P = |Y| N$, $H = Q E + P$, $\alpha_{\mathrm{num}} = \max_i \sum_j H_{ij}$, and $y_{0,M} = Y \mathbf{1}$ in exact `int64`, and verifies $\alpha_{\mathrm{num}} < Q M$ and $(Q M - \alpha_{\mathrm{num}})(-\min_i y_{0,M}[i]) > \max_r (H |y_{0,M}|)_r$, certifying $\min_i y(t)_i < 0$ for every $t \in [3 - \rho, 3 + \rho]$.
- Every remaining boundary candidate is certified impossible across the entire box $B_\rho$ in **100% exact `Fraction` arithmetic** via exact univariate Bernstein polynomials for equilibrium non-positivity ($d(t) p_i(t) \le 0$ on $[3 - \rho, 3 + \rho]$) or Hurwitz instability ($c_k(s', t_{\min}) \le 0$ or $H_h(s') \le 0$ on $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$), exact `Fraction` Rump/Rouché, and recursive box subdivision if needed.

---

## Verification & Performance

- **9-neuron positive control:** Certified strictly positive and Hurwitz-stable everywhere on $|s - 3|, |t - 3| \le 1/448$ (hence also on $B_{1/16384}$).
- **Uniform exclusion on $B_{1/16384}$:**
  - $n = 8, \mathrm{cost} \ge 22$: certified directly ($c_2(s', t_{\min}) < 0$ everywhere on $B_{1/16384}$).
  - $n = 8, \mathrm{cost} \in \{19, 20, 21\}$: `15,752` exact rational DFS nodes certified empty (`1,961` exact `Fraction` Rump + `25` exact `Fraction` Rouché disk certificates, `1.39 s`).
  - $2 \le n \le 6$: `12,321` reduced graphs certified empty (`0.06 s`, `0` fallbacks).
  - $n = 7, \mathrm{cost} \le 16$: `3,283,781` reduced graphs certified empty (`1.07 s`, `20` exact `Fraction` fallbacks).
  - $n = 8, \mathrm{cost} \le 18$: `289,840,612` leaves (`251,237` surviving `k = 8` Maclaurin/H3, `36,190` exact `Fraction` fallbacks) certified empty (`196.28 s`).
- **Measured runtime & memory (`/usr/bin/time -l python3 -I run.py`, Python 3.13, single-threaded):** **`164.2 s` CPU** (`163.19 s` user + `1.04 s` sys; `198.89 s` wall), **`237.5 MiB` peak memory footprint** (`298.6 MiB` max RSS), well inside the 600 s / 2 GiB sandbox limits. Compatible with Python 3.9–3.13.
- **Format & claim checks:** `tools/biology_evidence_check.py` (`OK`) and `tools/biology_claim.py` (`certified: [9, 9]`).
