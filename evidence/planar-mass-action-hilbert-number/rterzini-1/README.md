# Exact Rational Certification of $W(3) \ge 4$ and $M(3) \ge 4$

## 1. Main Result

We certify that the planar weakly reversible trimolecular chemical Hilbert number satisfies
$$W(3) \ge 4 \qquad \text{and hence} \qquad M(3) \ge 4,$$
improving on the previous lower bound $W(3) \ge 3$, $M(3) \ge 3$ (Craciun–Erban, *J. Math. Biol.* 2025, arXiv:2406.05057; Boros–Hofbauer, *EJQTDE* 2022, arXiv:2202.10406).

Specifically, we exhibit an explicit **23-reaction, 1-SCC weakly reversible trimolecular mass-action network** ($\mathcal{N} \in \mathbb{W}_3 \subset \mathbb{M}_3$) on all 10 complexes of $\Delta_3 = \{(\alpha, \beta) \in \mathbb{Z}_{\ge 0}^2 : \alpha + \beta \le 3\}$ with strictly positive integer rate constants $k_r^* \in \mathbb{Z}_{>0}$ ($\gcd = 1$), and certify with 100% exact rational arithmetic (pure Python 3.12 stdlib `fractions.Fraction`, zero floating-point operations) that:
1. $(x_0, y_0) = (1, 1) \in \mathbb{R}^2_{>0}$ is an exact **weak focus of order $4$** ($V_0 = V_1 = V_2 = V_3 = 0$, $V_4 > 0$).
2. Both the $4 \times 4$ individual-rate Bautin unfolding Jacobian $M_{\text{raw}}$ (with respect to `r00`, `r01`, `r02`, `r03`) and the $4 \times 4$ block-lower-triangular Hopf-subspace unfolding Jacobian $M_{\text{Hopf}}$ (on the equilibrium- and trace-preserving subspace $\mathcal{H}$) have exact nonzero rational determinants.
3. By Bautin's theorem, the Inverse Function Theorem, openness of strict sign alternation and rate positivity $\mathbb{R}_{>0}^{23}$, density of $\mathbb{Q}_{>0}^{23}$, and Rouché's theorem, there exists a strictly positive rational rate vector $\mathbf{k} \in \mathbb{Q}_{>0}^{23}$ on the exact same $\mathbb{W}_3$ reaction graph possessing **at least $4$ distinct hyperbolic limit cycles in $\mathbb{R}^2_{>0}$**.

---

## 2. Explicit 23-Reaction, 1-SCC $\mathbb{W}_3$ Network

All 23 reactions are distinct, have no self-loops, satisfy $\alpha + \beta \le 3$ and $\alpha' + \beta' \le 3$, have strictly positive integer rates $k_r^* \in \mathbb{Z}_{>0}$ with $\gcd(k_0^*, \dots, k_{22}^*) = 1$, and form a **single strongly connected component** containing all 10 complexes of $\Delta_3$ (Tarjan SCCs == BFS WCCs == 1 linkage class, hence weakly reversible $\mathbb{W}_3$).

| ID | Reactant $(\alpha, \beta)$ | Product $(\alpha', \beta')$ | Reaction | Exact Rate $k_r^* \in \mathbb{Z}_{>0}$ | Role |
|---:|:---:|:---:|:---|---:|:---|
| `r00` | `(0, 0)` | `(0, 1)` | $\varnothing \to Y$ | `653329452003241809` | Pivot 1 ($M_{\text{raw}}$) |
| `r01` | `(0, 0)` | `(1, 0)` | $\varnothing \to X$ | `1081086525618913403` | Pivot 2 ($M_{\text{raw}}$) |
| `r02` | `(0, 1)` | `(0, 0)` | $Y \to \varnothing$ | `4010941846729730294` | Pivot 3 ($M_{\text{raw}}$) |
| `r03` | `(0, 1)` | `(1, 1)` | $Y \to X + Y$ | `360444214841654497` | Pivot 4 ($M_{\text{raw}}$) |
| `r04` | `(0, 2)` | `(0, 1)` | $2Y \to Y$ | `1` | 1-SCC bridge |
| `r05` | `(0, 2)` | `(0, 3)` | $2Y \to 3Y$ | `3353383064606061239` | |
| `r06` | `(0, 2)` | `(1, 2)` | $2Y \to X + 2Y$ | `553600031587844241` | |
| `r07` | `(0, 3)` | `(0, 2)` | $3Y \to 2Y$ | `571310689335912141` | |
| `r08` | `(0, 3)` | `(1, 2)` | $3Y \to X + 2Y$ | `703320440003080306` | |
| `r09` | `(1, 0)` | `(0, 0)` | $X \to \varnothing$ | `2514900199035894707` | |
| `r10` | `(1, 0)` | `(1, 1)` | $X \to X + Y$ | `1073822061407504867` | |
| `r11` | `(1, 0)` | `(2, 0)` | $X \to 2X$ | `1` | 1-SCC bridge |
| `r12` | `(1, 1)` | `(0, 1)` | $X + Y \to Y$ | `1995596737883997476` | |
| `r13` | `(1, 1)` | `(1, 0)` | $X + Y \to X$ | `164538600140161888` | |
| `r14` | `(1, 2)` | `(0, 2)` | $X + 2Y \to 2Y$ | `43361883698669056` | |
| `r15` | `(1, 2)` | `(0, 3)` | $X + 2Y \to 3Y$ | `2173510814498416103` | |
| `r16` | `(2, 0)` | `(2, 1)` | $2X \to 2X + Y$ | `502062423468826077` | |
| `r17` | `(2, 0)` | `(3, 0)` | $2X \to 3X$ | `2730993424527893444` | |
| `r18` | `(2, 1)` | `(1, 2)` | $2X + Y \to X + 2Y$ | `1` | 1-SCC bridge |
| `r19` | `(2, 1)` | `(2, 0)` | $2X + Y \to 2X$ | `426021713770501262` | |
| `r20` | `(2, 1)` | `(3, 0)` | $2X + Y \to 3X$ | `2628392209551583898` | |
| `r21` | `(3, 0)` | `(2, 0)` | $3X \to 2X$ | `582049527467072753` | |
| `r22` | `(3, 0)` | `(2, 1)` | $3X \to 2X + Y$ | `748417683546919694` | |

The induced mass-action ODE $\dot x = f(x, y)$, $\dot y = g(x, y)$ is constructed directly from the reaction list in `run.py` and verified to satisfy $\deg(f) = \deg(g) = 3$, no negative cross-effect ($f_{0j} \ge 0$, $g_{i0} \ge 0$), and trimolecular total-degree dissipation ($f_{ij} + g_{ij} \le 0$ for $i + j = 3$). At $(x_0, y_0) = (1, 1) \in \mathbb{R}^2_{>0}$, exact binomial translation gives
$$f(1, 1) = g(1, 1) = 0, \qquad J_0 = \begin{pmatrix} 0 & -\omega \\ \omega & 0 \end{pmatrix}, \qquad \omega = 223344326700000000 > 0,$$
with $\operatorname{tr}(J_0) = 0$ and $\Delta_0 = \det(J_0) = \omega^2 = 49882688269076332890000000000000000 > 0$.

---

## 3. Exact Mathematical Certification Method (Route B — Bautin Unfolding)

### 3.1 Zero-Square-Root Real-Jordan Normalization over $\mathbb{Q}$ and $R = \mathbb{Q}[\varepsilon]/(\varepsilon^2)$

For any translated system $(\tilde f, \tilde g)$ with $\tilde f(0, 0) = \tilde g(0, 0) = 0$ and Jacobian $J = \begin{pmatrix} a & b \\ c & d \end{pmatrix}$ having primal $b \ne 0$ and primal $\Delta > 0$, define
$$\mu = \frac{a + d}{2}, \qquad \hat a = \frac{a - d}{2}, \qquad \Delta = -\hat a^2 - bc = \det(J) - \mu^2, \qquad T = \begin{pmatrix} -b & 0 \\ \hat a & 1 \end{pmatrix}.$$
Under $(X, Y)^\top = T (u, \tilde v)^\top$, we obtain the exact rational real-Jordan form without taking any square roots:
$$\dot u = \mu u - \tilde v + P(u, \tilde v), \qquad \dot{\tilde v} = \Delta u + \mu \tilde v + Q(u, \tilde v), \qquad P, Q = O(\|(u, \tilde v)\|^2).$$
With $E(u, \tilde v) = \Delta u^2 + \tilde v^2$ and $H_2 = \frac{1}{2} E$, we solve for a degree-$10$ polynomial Lyapunov function $H = \sum_{d=2}^{10} H_d$ and scalars $V_0, \dots, V_4$ satisfying the degree-$10$ homological identity
$$\frac{\partial H}{\partial u} \dot u + \frac{\partial H}{\partial \tilde v} \dot{\tilde v} \equiv \sum_{m=0}^{4} V_m \, E(u, \tilde v)^{m+1} \pmod{(u, \tilde v)^{11}}.$$

### 3.2 Exact $O(d)$ Homological Solver, Euler-Degree Term & Independent Polynomial-Identity Check

At degree $2$, $V_0 = \mu = \frac{1}{2}\operatorname{tr}(J)$. At each degree $d = 3, \dots, 10$, the full linear operator is $\mathcal{L}_\Delta + d\mu I$ where $\mathcal{L}_\Delta = -\tilde v \partial_u + \Delta u \partial_{\tilde v}$. Over $R = \mathbb{Q}[\varepsilon]/(\varepsilon^2)$ with $\mu(\varepsilon) = \varepsilon \mu_1$, we have the exact identity $d\mu(\varepsilon) H_d(\varepsilon) = \varepsilon d\mu_1 H_d^{(0)}$, so moving $-d\mu(\varepsilon) H_d^{(0)}$ to the right-hand side reduces the equation to $\mathcal{L}_\Delta(H_d) - \delta_{d,\text{even}} V_{d/2-1} E^{d/2} = b^{\text{adj}}$.
- Odd degrees decouple into two 1-pass $O(d)$ recurrences.
- Even degrees $d = 2m+2$ fix the 1D kernel gauge $h_0 = 0$, determine $V_m$ in closed form via exact Wallis telescoping weights $W_s = \Delta^s (2s-1)!!(2m+1-2s)!!$, solve the odd coefficients in one pass, and assert the final-row algebraic consistency identity $-h_{d-1} - V_m - b_d^{\text{adj}} = 0$.

**Zero-Trust Direct Polynomial-Identity Self-Check**: After every unperturbed or dual-number solve, `run.py` independently multiplies out $(\partial_u H)\dot u + (\partial_{\tilde v} H)\dot{\tilde v} - \sum_{m=0}^4 V_m E^{m+1}$ directly in $\mathbb{Q}[u, \tilde v]$ or $R[u, \tilde v]$ truncated at degree $10$, and asserts that **every monomial coefficient up to total degree $10$ is identically zero**.

For the unperturbed network, `run.py` certifies:
$$V_0 = V_1 = V_2 = V_3 = 0, \qquad V_4 = \frac{2346020824356973084913954908350078051318838757}{175645125535334400000000} > 0.$$

### 3.3 Dual-Basis Unfolding Jacobians (`M_raw` and `M_Hopf`)

For any rate perturbation direction $\mathbf{v} \in \mathbb{Q}^{23}$ with $\mathbf{k}(\varepsilon) = \mathbf{k}^* + \varepsilon \mathbf{v} \in R^{23}$, `run.py` computes the exact Implicit Function Theorem equilibrium drift $J_0 (\delta x_0, \delta y_0)^\top = -(f_1(1,1), g_1(1,1))^\top$, asserts $\tilde f(0,0) = \tilde g(0,0) = 0$ in $R$, runs the exact Dual real-Jordan normalization and Dual homological solver, verifies the direct degree-$10$ polynomial identity over $R[u,\tilde v]$, and extracts the exact first derivatives $(\partial_\varepsilon V_0, \partial_\varepsilon V_1, \partial_\varepsilon V_2, \partial_\varepsilon V_3)^\top$.

We certify **two** nonsingular $4 \times 4$ unfolding Jacobians via exact fraction-free-equivalent rational Gaussian elimination:
1. **Individual Reaction-Rate Jacobian $M_{\text{raw}}$** (unit perturbations of `r00`, `r01`, `r02`, `r03`):
   $$\det(M_{\text{raw}}) = -\frac{27071115390764328199902370055549322490213396161964798113175967555086524895568409792521}{53435461713728989092644236002733704875090116608000000000000000000000000000000} \ne 0.$$
2. **Block-Lower-Triangular Hopf-Subspace Jacobian $M_{\text{Hopf}}$** using four 2-sparse exact integer vectors in $\mathbb{Z}^{23}$:
   - $\mathbf{u}^{(1)} = \mathbf{e}_{\text{r00}} + \mathbf{e}_{\text{r02}}$: $\delta x_0 = \delta y_0 = 0$, $\delta V_0 = -1/2 \ne 0$;
   - $\mathbf{u}^{(2)} = \mathbf{e}_{\text{r01}} - \mathbf{e}_{\text{r03}}$, $\mathbf{u}^{(3)} = \mathbf{e}_{\text{r01}} - \mathbf{e}_{\text{r06}}$, $\mathbf{u}^{(4)} = \mathbf{e}_{\text{r00}} - \mathbf{e}_{\text{r10}}$: all satisfy $\delta x_0 = \delta y_0 = 0$ and $\delta(\operatorname{tr}\,J) = 0$ ($\delta V_0 = 0$) identically, keeping the equilibrium fixed on the classical Hopf manifold $\mathcal{H}$.

   Exact certification verifies the block-triangular factorization
   $$\det(M_{\text{Hopf}}) = \left(-\frac{1}{2}\right) \cdot \det(M_{\text{Hopf}}[1:, 1:]) = -\frac{11941452334249063976384158432149941202151706194416739664760713}{14500089968638949305530063442736578560000000000000000000} \ne 0.$$

### 3.4 Deduction of 4 Distinct Hyperbolic Limit Cycles in $\mathbb{R}^2_{>0}$ for a Rational-Rate $\mathbb{W}_3$ Network

Because the homological linear operators at degrees $d = 3, \dots, 10$ are invertible at $\boldsymbol{\varepsilon} = 0$, the solutions $H(\boldsymbol{\varepsilon})$ and $V_0(\boldsymbol{\varepsilon}), \dots, V_4(\boldsymbol{\varepsilon})$ are real-analytic in a neighborhood $U \subset \mathbb{R}^4$ of $0$. Along one counterclockwise revolution of the Poincaré return map $P(r; \boldsymbol{\varepsilon})$, $\Phi(r; \boldsymbol{\varepsilon}) := H(P(r;\boldsymbol{\varepsilon}), 0; \boldsymbol{\varepsilon}) - H(r, 0; \boldsymbol{\varepsilon}) = \sum_{m=0}^4 V_m(\boldsymbol{\varepsilon}) I_m(r;\boldsymbol{\varepsilon}) + O(r^{11})$ with $I_m(r;0) = \frac{2\pi}{\sqrt{\Delta_0}}\Delta_0^{m+1} r^{2m+2} + O(r^{2m+3})$. Since $V_0(0)=\dots=V_3(0)=0$, $V_4(0) > 0$, and $\det D_{\boldsymbol{\varepsilon}}(V_0, V_1, V_2, V_3)|_0 \ne 0$, the Inverse Function Theorem yields arbitrarily small $\boldsymbol{\varepsilon} \in U$ producing strict sign alternation $\operatorname{sgn}(\Phi(r_j;\boldsymbol{\varepsilon})) = (-1)^{4-j}$ at five radii $0 < r_0 < r_1 < r_2 < r_3 < r_4$. Strict sign alternation at five fixed radii, confinement of the perturbed equilibrium and cycles inside $\mathbb{R}^2_{>0}$, and strict positivity $\mathbf{k}(\boldsymbol{\varepsilon}) \in \mathbb{R}_{>0}^{23}$ are all **open conditions** in $\boldsymbol{\varepsilon}$. Since $\mathbb{Q}^4$ is dense in $\mathbb{R}^4$, there exists a rational perturbation $\boldsymbol{\varepsilon} \in \mathbb{Q}^4$ yielding strictly positive rational rates $\mathbf{k}(\boldsymbol{\varepsilon}) \in \mathbb{Q}_{>0}^{23}$ on the exact same 1-SCC $\mathbb{W}_3$ reaction graph with at least $4$ distinct limit cycles in $\mathbb{R}^2_{>0}$. Finally, by the half-return-map symmetry and Rouché's theorem applied to $P(r; 0) - r = c_4 r^9 + O(r^{10})$ (multiplicity $9$ at $0$), all $4$ positive roots of $P(r;\boldsymbol{\varepsilon}) - r = 0$ are simple, i.e., **hyperbolic**.

---

## 4. Exact Error Analysis

There is **zero numerical approximation error**. Every step—network graph validation (Tarjan SCCs and BFS WCCs), mass-action ODE assembly, binomial translation, real-Jordan transformation, $O(d)$ homological solution, direct degree-$10$ polynomial-identity verification (9 independent checks total: 1 primal + 4 `M_raw` dual + 4 `M_Hopf` dual), and exact Gaussian-elimination determinants—executes exclusively in exact arbitrary-precision arithmetic over $\mathbb{Z}$, $\mathbb{Q}$ (`fractions.Fraction`), and $\mathbb{Q}[\varepsilon]/(\varepsilon^2)$. No `float`, `numpy`, or `mpmath` operations are used anywhere in `run.py`.

---

## 5. Verification Commands and Measured Runtimes

Run from the repository root:

```bash
python3 -I tools/biology_evidence_check.py \
  --author rterzini \
  --problem planar-mass-action-hilbert-number \
  evidence/planar-mass-action-hilbert-number/rterzini-1/run.py \
  evidence/planar-mass-action-hilbert-number/rterzini-1/claim.json \
  evidence/planar-mass-action-hilbert-number/rterzini-1/README.md

BIOLOGY_SANDBOX=docker bash tools/biology_run.sh \
  evidence/planar-mass-action-hilbert-number/rterzini-1 \
  problems/planar-mass-action-hilbert-number.json

BIOLOGY_SANDBOX=docker bash tools/biology_run.sh \
  evidence/planar-mass-action-hilbert-number/rterzini-1

BIOLOGY_SANDBOX=unshare bash tools/biology_run.sh \
  evidence/planar-mass-action-hilbert-number/rterzini-1
```

Measured results on a single-CPU Docker sandbox (`lts-biology-run`, `--cpus 1 --memory 2g --network none`) and `unshare` sandbox:
- `tools/biology_evidence_check.py`: `RC=0` (`OK: ready for its check`), wall-clock ~`0.4 s`.
- `BIOLOGY_SANDBOX=docker` with `problems/planar-mass-action-hilbert-number.json`: `RC=3` (`certified: [4, 4]` + `needs review:` because the problem JSON specifies no machine-readable `"target"`), wall-clock ~`1.7 s`.
- `BIOLOGY_SANDBOX=docker` (containment check): `RC=0` (`certified: [4, 4]`), wall-clock ~`1.5 s`.
- `BIOLOGY_SANDBOX=unshare` (containment check): `RC=0` (`certified: [4, 4]`), wall-clock ~`1.1 s` (pure Python 3.12 stdlib execution `< 1 s`).
