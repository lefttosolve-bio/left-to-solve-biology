# `competitive-lv3-limit-cycles`: Certified Order-8 Weak Focus and 8 Hyperbolic Limit Cycles in Zeeman Class 26

Problem: https://lefttosolve.com/biology/p/competitive-lv3-limit-cycles

## Summary of Result

We rigorously prove that the normalized strictly competitive three-species quadratic Lotka–Volterra system
$$\dot x_i = x_i \sum_{j=1}^3 a_{ij}(1 - x_j), \qquad A = (a_{ij})_{1 \le i,j \le 3} = \begin{pmatrix} a & b & c \\ d & e & f \\ g & h & i \end{pmatrix} \in \mathbb{R}^{3\times 3}_{>0},$$
admits an isolated **order-8 weak focus** $A_*$ strictly inside **Zeeman's stable-nullcline Class 26** on the Hopf hypersurface $\mathcal{H} = \{A > 0 : \operatorname{tr}(A) S(A) - \det(A) = 0,\ S(A) > 0\}$, with full-rank $7 \times 7$ focal Jacobian $\partial(L_1, \dots, L_7)/\partial(b, d, e, f, g, h, i)$ and strict Hopf transversality $\partial_c \alpha > 0$.

By parameter-dependent center-manifold reduction and the Bautin–Rolle local unfolding theorem, this establishes **sharp local cyclicity 8** (and 7 on $\mathcal{H}$) at $A_*$ and proves the existence of a nonempty open set in $\mathbb{R}^{3\times 3}_{>0} \cap \text{Class 26}$ — and hence dense explicit rational matrices $A \in \mathbb{Q}^{3\times 3}_{>0}$ in Zeeman Class 26 — possessing **at least 8 distinct coexisting hyperbolic limit cycles** in $\mathbb{R}^3_{>0}$.

This improves the per-class certified lower bound for **Zeeman Class 26** from **5** (Wang, Shao & Dai, arXiv:2611.29524v2, Dec 2026) to **8**, saturating all 8 effective local unfolding parameters of the normalized three-species competitive Lotka–Volterra family inside Class 26.

## Method and Rigorous Verification in `run.py`

### 1. Exact Outward-Rounded Integer-Interval Arithmetic (`Iv`)
`run.py` uses only the Python standard library (`fractions`, `math`, `json`) with zero floating-point operations in any proof decision. Every real quantity is enclosed in a fixed-scale binary integer interval $[l \cdot 2^{-B}, u \cdot 2^{-B}]$ with $B = 560$ ($\approx 168.5$ decimal digits) using exact Python big-integer arithmetic:
- Rational inputs $p/q$ are enclosed by $\lfloor p \cdot 2^B / q \rfloor$ and $\lceil p \cdot 2^B / q \rceil$.
- Addition and subtraction are exact; multiplication uses exact integer products shifted with exact floor (`m >> B`) and exact ceiling (`-((-M) >> B)`).
- Division enforces $0 \notin [b_{\mathrm{lo}}, b_{\mathrm{hi}}]$ and computes exact integer floor/ceiling bounds on $(a \cdot 2^B)/b$.
- Square root enforces $a_{\mathrm{lo}} > 0$ and uses `math.isqrt(a.lo << B)` for the lower bound and exact ceiling integer square root for the upper bound.

### 2. Hopf Hypersurface Chart and 3D Poincaré–Lyapunov Focal Recursion
Fixing the time scale $a = 1$, the remaining seven entries $\xi = (b, d, e, f, g, h, i) \in \mathbb{R}^7_{>0}$ determine $c$ globally on $\mathcal{H}$ via
$$c(\xi) = \frac{\operatorname{tr}(A) S_0 - D_0}{d h + (1 + i) g},$$
where $\operatorname{tr}(A) = 1 + e + i$, $S_0 = e + i + ei - bd - fh$, and $D_0 = (ei - fh) - b(di - fg)$. On $\mathcal{H}$, $J = -A$ has eigenvalues $\pm \mathrm{i}\omega$ ($\omega = \sqrt{S} = \sqrt{S_0 - cg} > 0$) and $-\operatorname{tr}(A) < 0$, and the real part $\alpha$ of the oscillatory eigenvalue pair satisfies the exact transversality identity
$$\frac{\partial \alpha}{\partial c} = \frac{d h + (1 + i) g}{2\bigl(S + (\operatorname{tr} A)^2\bigr)} > 0.$$

Transforming $u = x - \mathbf{1} = z q + \bar z \bar q + w v_{\mathrm{st}}$ in the eigenbasis $P = [q\ \bar q\ v_{\mathrm{st}}]$ (normalized to unit first entry via the cross products of the first two rows of $A + \mathrm{i}\omega I$ and $A - \operatorname{tr}(A)I$), `run.py` evaluates the three-dimensional Poincaré–Lyapunov formal first-integral recursion (Edneral et al. 2012; Romanovski–Shafer 2014; Wang–Shao–Dai 2026): starting from $V_2(z, \bar z, w) = z\bar z$, for $3 \le n \le 18$ we compute $R_n = DV_{n-1}\,Q$, extract $L_j(A) = \Pi_{2j+2} R_{2j+2} / (z\bar z)^{j+1}$ for even $n = 2j+2$ ($j = 1, \dots, 8$), and invert the linear Lie operator $\mathcal{L}(z^j \bar z^k w^\ell) = (\mathrm{i}\omega(j-k) - \ell\operatorname{tr} A) z^j \bar z^k w^\ell$ termwise on $\ker\Pi_n$.

### 3. Parameter Box, Krawczyk Contraction, and Domain Checks
Around the 125-decimal-digit rational center $\xi_0 = (b_0, d_0, e_0, f_0, g_0, h_0, i_0)$ with approximate values
$$b_0 \approx 0.21455945, \quad d_0 \approx 0.24125926, \quad e_0 \approx 0.12095882, \quad f_0 \approx 0.20708885,$$
$$g_0 \approx 0.52674355, \quad h_0 \approx 0.05096216, \quad i_0 \approx 0.01460215, \quad c(\xi_0) \approx 0.13044087,$$
we set the closed rational box $X = \{\xi \in \mathbb{R}^7 : \|\xi - \xi_0\|_\infty \le \Delta\}$ with $\Delta = 10^{-45}$.

`run.py` computes $F(\xi_0) = (L_1(\xi_0), \dots, L_7(\xi_0))$ in `Iv`, computes the full $7 \times 7$ interval Jacobian enclosure $DF(X)$ via 7-variable forward-mode automatic differentiation (`Jet` / `CJet` over `Iv`), inverts the exact rational midpoint Jacobian $DF_{\mathrm{mid}}$ in exact `Fraction` arithmetic to form the preconditioner $Y$, and rigorously verifies:
1. **Positivity and nondegeneracy on all of $X$**: $A_{ij}(X) > 0$ for all $i,j$, $dh + (1+i)g > 0$, $S(X) > 0$, $\omega(X) \subset [0.079373770346, 0.079373770347] > 0$, $\operatorname{tr}(A)(X) > 1.135 > 0$, $\partial_c \alpha(X) > 0.210 > 0$, $|q_0(X)|^2 > 0$, $0 \notin v_0(X)$, and $|\det P(X)|^2 > 0$.
2. **Exact Zeeman Class 26 across all of $X$**: Writing $r = A\mathbf{1}$ and axial invasion rates $\lambda_{ij} = r_j - a_{ji} r_i / a_{ii}$:
   - $\lambda_{01}(X) > 0$, $\lambda_{10}(X) > 0$ (coexistence equilibrium $E_{01} \in \mathbb{R}^2_{>0}$ with $\det A_{01}(X) > 0$ and planar invasion eigenvalue $Q_2(X) > 0$),
   - $\lambda_{02}(X) < 0$, $\lambda_{20}(X) < 0$ (bistable saddle $E_{02} \in \mathbb{R}^2_{>0}$ with $\det A_{02}(X) < 0$ and planar invasion eigenvalue $Q_1(X) < 0$),
   - $\lambda_{12}(X) > 0$, $\lambda_{21}(X) < 0$ (no planar equilibrium on edge $(1,2)$).
   All invasion eigenvalues are separated from zero by a relative margin $> 8.9\%$.
3. **Krawczyk contraction**: $q = \|I - Y\,DF(X)\|_\infty \le 1.75 \times 10^{-19} \ll 1$, $\|Y F(\xi_0)\|_\infty \le 4.74 \times 10^{-126}$, and $\max_{1\le k\le 7} \bigl(|(Y F(\xi_0))_k| + q_k \Delta\bigr) / \Delta \le 1.75 \times 10^{-19} \ll 1$ (so $h_k \le 1.75 \times 10^{-64} \ll \Delta = 10^{-45}$). By the Krawczyk fixed-point theorem, there exists a unique zero $\xi_* \in \operatorname{int}(X)$ of $F(\xi) = (L_1, \dots, L_7) = 0$, and $DF(\xi_*)$ is strictly nonsingular (since $\|I - Y DF(\xi_*)\|_\infty \le q < 1$).
4. **Exact order 8**: $L_8(X) \subset [-3.645918411313, -3.645918411312] < 0$, so $L_8(\xi_*) \ne 0$.

### 4. From Certified Order-8 Focus to 8 Hyperbolic Limit Cycles in Class 26
Let $A_* = A(\xi_*) \in \mathcal{H} \cap \text{Class 26}$. Adjoining $\dot A = 0$ yields a local $C^{20}$ parameter-dependent 2D center manifold $W_A^c$ containing all small periodic orbits near $\mathbf{1}$ (Carr 1981; Vanderbauwhede 1989). Restricting the degree-18 Lyapunov polynomial $V$ to $W_A^c$ yields $\dot V|_{W_A^c} = \sum_{j=1}^8 L_j(A) s^{j+1} + O(s^{19/2})$ ($s = |z|^2$) on $\mathcal{H}$. Because $DF(\xi_*)$ is invertible and $L_8(A_*) < 0$, for sufficiently small $\delta > 0$ the inverse function theorem on $\mathcal{H}$ produces $A_\delta \in \mathcal{H} \cap \text{Class 26}$ matching $(L_1, \dots, L_7)$ to the coefficients of $L_8(A_*) s^2 \prod_{k=1}^7 (s - k\delta)$, forcing $\dot V|_{W_{A_\delta}^c}$ to strictly alternate sign on the 8 nested ovals $V|_{W_{A_\delta}^c} = (k - \tfrac12)\delta$ ($k = 1, \dots, 8$) and creating 7 positive fixed points of the Poincaré return map $P_{A_\delta}$. Finally, perturbing $c$ slightly using $\partial_c \alpha(A_*) > 0$ so that $\alpha$ has sign opposite to the innermost oval preserves all 7 sign changes while giving $P_A'(0) = \exp(2\pi\alpha/\omega) \ne 1$, creating an 8th positive fixed point near $0$. Because $1 + 2(8) = 17$ saturates the Bautin–Rolle multiplicity bound $\partial_\sigma^{17} (P_{A_*}(\sigma) - \sigma) \ne 0$, all 8 small periodic orbits are simple (hyperbolic on $W_A^c$, with the transverse Floquet multiplier near $\exp(-2\pi \operatorname{tr}(A_*)/\omega_*) < 1$). Since hyperbolicity, entrywise positivity, and the strict Zeeman Class 26 inequalities are open conditions, an entire open neighborhood in $\mathbb{R}^{3\times 3}_{>0}$ — and hence dense rational matrices $A \in \mathbb{Q}^{3\times 3}_{>0}$ in Zeeman Class 26 — possesses at least 8 distinct hyperbolic limit cycles in $\mathbb{R}^3_{>0}$.

## Expected Runtime

~1–2 seconds on a single CPU core in pure Python 3.12+ (standard library only, < 50 MB RAM).

## References

- M. L. Zeeman (1993), *Hopf bifurcations in competitive three-dimensional Lotka–Volterra systems*, Dyn. Stab. Syst. 8(3), 189–217.
- P. van den Driessche & M. L. Zeeman (1998), *Three-dimensional competitive Lotka–Volterra systems with no periodic orbits*, SIAM J. Appl. Math. 58(1), 227–234.
- C. Christopher (2005), *Estimating limit cycle bifurcations from centers*, Trends in Mathematics, Birkhäuser, 23–35.
- H. A. Wang, Y. Shao & W. P. Dai (2026), *Nine hyperbolic limit cycles in a three-dimensional competitive Lotka–Volterra system*, arXiv:2611.29524v2.
