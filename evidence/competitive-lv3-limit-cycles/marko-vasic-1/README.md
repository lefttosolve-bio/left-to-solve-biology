# Certified Zeeman Class 26 Weak Focus of Order 6 (`competitive-lv3-limit-cycles`)

## Result Summary

This submission certifies a strictly positive critical interaction matrix
$A_* \in \mathbb{R}_{>0}^{3 \times 3}$ on the normalized Hopf hypersurface
$\mathcal{H}$ in **Zeeman class 26** at which the positive equilibrium
$\mathbf{1} = (1, 1, 1)^T$ of the strictly competitive 3D Lotka–Volterra system

$$\dot x_i = x_i \sum_{j=1}^{3} a_{ij}(1 - x_j), \qquad A = (a_{ij}) = \begin{pmatrix} a & b & c \\ d & e & f \\ g & h & i \end{pmatrix}, \quad a_{ij} > 0,$$

is a **weak focus of exact order $m = 6$** with a full-rank $5 \times 5$
focal-value Jacobian along $\mathcal{H}$, strict transverse Hopf crossing
$\partial_c \alpha > 0$, and strictly bounded Zeeman class 26 boundary
eigenvalue signs.

- **Zeeman class**: **26**
- **Certified local limit cycle count**: **$\ge 6$** distinct hyperbolic
  limit cycles (`{"interval": ["6", "6"]}`) — existing at infinitely many
  rational matrices $A \in \mathbb{Q}_{>0}^{3 \times 3}$ in an open neighborhood
  of the unfolded critical matrix.
- **Previous per-class record beaten**: **5** in Zeeman class 26
  (Wang, Shao, and Dai, preprint arXiv:2611.29524, 2026, Table 4 /
  `class_26_order_5.json`).
- **Verification route**: Route B (purely algebraic 3D Poincaré–Lyapunov formal
  first-integral recursion with outward-rounded `mpmath.iv` interval arithmetic
  and Krawczyk contraction — zero ODE integration).

---

## Hopf Chart and 3D Poincaré–Lyapunov Formal First-Integral Recursion

Translating to $u = x - \mathbf{1}$ gives $\dot u = J u + Q(u)$ with $J = -A$
and $Q(u) = -\operatorname{diag}(u) A u$. The characteristic polynomial of $J$ is
$$\lambda^3 + \tau \lambda^2 + S \lambda + D,$$
where $\tau = \operatorname{tr} A = a + e + i$, $S = ae + ai + ei - bd - cg - fh$
is the sum of principal $2 \times 2$ minors of $A$, and $D = \det A$.

Fixing $a = 1$ by time rescaling, the 7D Hopf hypersurface
$\mathcal{H} = \{A > 0 : D = \tau S,\ S > 0\}$ is globally parameterized by
$(b, d, e, f, g, h, i)$ via
$$\delta_c = dh + (a+i)g > 0, \qquad
c = \frac{\tau S_0 - D_0}{\delta_c}, \qquad
S = S_0 - cg > 0, \qquad
\omega = \sqrt{S} > 0,$$
where $S_0 = ae + ai + ei - bd - fh$ and
$D_0 = aei - afh - bdi + bfg$. Implicit differentiation of the characteristic
polynomial at $\lambda = \mathrm{i}\omega$ gives the strict Hopf transversality
condition
$$\partial_c \alpha = \frac{\delta_c}{2(S + \tau^2)} > 0,$$
where $\alpha = \operatorname{Re}\lambda$.

We form the eigenbasis $P = [q\ \ \bar q\ \ v_{\mathrm{st}}]$ solving
$(A + \mathrm{i}\omega I)q = 0$ and $(A - \tau I)v_{\mathrm{st}} = 0$ by taking
the cross product of the first two rows of each matrix and normalizing each
vector to unit first entry ($\tilde q_1 = bf - c(e + \mathrm{i}\omega) \ne 0$,
$\tilde v_1 = bf + c(a+i) > 0$). In eigencoordinates
$y = (z, \bar z, w)^T = P^{-1}u$, the quadratic part
$\tilde Q(y) = -P^{-1}\bigl((Py) \odot (APy)\bigr)$ uses
$APy = P \operatorname{diag}(-\mathrm{i}\omega, \mathrm{i}\omega, \tau)y$;
the $(1,1,0)$ coefficient cancels identically since
$-\mathrm{i}\omega + \mathrm{i}\omega = 0$, leaving 5 quadratic monomials
$(2,0,0), (0,2,0), (1,0,1), (0,1,1), (0,0,2)$.

Following Edneral–Mahdi–Romanovski–Shafer (2012), Romanovski–Shafer (2014),
García–Maza–Shafer (2018), and Wang–Shao–Dai (arXiv:2611.29524), we construct
$V = z\bar z + \sum_{n=3}^{14} V_n(z, \bar z, w)$ recursively for
$n = 3, \dots, 2m+2 = 14$ by computing $R_n = DV_{n-1}\,\tilde Q$, extracting
$L_r(A) = \operatorname{coeff}_{r+1,r+1,0}(R_{2r+2}) \in \mathbb{R}$ (with
resonant coefficient $v_{r+1,r+1,0} = 0$), and setting all nonresonant terms via
$$v_{j,k,\ell} = -\frac{\operatorname{coeff}_{j,k,\ell}(R_n)}{\mathrm{i}\omega(j - k) - \ell\tau}, \qquad (j, k, \ell) \ne (r+1, r+1, 0).$$
Because $\omega > 0$ and $\tau > 0$, every nonresonant divisor is strictly
nonzero. `run.py` exploits exact conjugate symmetry
$v_{j,k,\ell} = \overline{v_{k,j,\ell}}$ and backward reachability pruning
(dropping terms with $\ell > 14 - n$ or $|j - k| > 3(14 - n)$, which cannot
reach $(7,7,0)$ by degree $14$).

---

## Certified Rational Box and Verification Results

We fix the three entries to exact short rationals:
$$a = 1, \qquad f = \frac{107}{10} = 10.7, \qquad h = \frac{237}{2000} = 0.1185,$$
and vary $\xi = (b, d, e, g, i)$ inside the closed box
$B = \xi_0 + [-\Delta, \Delta]^5$ with exact radius $\Delta = 10^{-40}$ and
70-digit rational center $\xi_0$:
- $b_0 = \texttt{2.388687338416385185688825998699278832769776555447164323427834083545354}$
- $d_0 = \texttt{0.7179114119678128064100780194780546665798611625145823232072455098092243}$
- $e_0 = \texttt{1.857192990718403371520715456122521897213224024465885978117451789199957}$
- $g_0 = \texttt{0.07570288174676168481191097312461099564862792949726198299709986770991771}$
- $i_0 = \texttt{0.5098245878961820699253986438337320906899987333485513721896100551861165}$

Every rational input (fixed entries, center coordinates, and $\Delta$) is
converted with `fractions.Fraction` and verified to satisfy exact outward
enclosure in `mpmath.iv` at `iv.dps = 130` (with an exact singleton dyadic
preconditioner $R \approx DF(\xi_0)^{-1}$ computed at `mp.dps = 150`).

Key certified enclosures over the entire box $B$ (from `run.py` inside the
CI-identical Docker sandbox):

| Quantity | Certified enclosure / bound |
|---|---|
| $c = a_{13}$ | `[1.88159018314189113248753346724, 1.88159018314189113248753346724]` ($> 0$) |
| $\tau = \operatorname{tr}(A)$ | `[3.367017578614585441446114, 3.367017578614585441446114]` ($> 0$) |
| $S = M(A)$ | `[0.1886025307488712956914375, 0.1886025307488712956914375]` ($> 0$) |
| $\omega = \sqrt{S}$ | `[0.4342839287250580444756044, 0.4342839287250580444756044]` ($> 0$) |
| $\det(A)$ | `[0.6350280364026475258708551, 0.6350280364026475258708551]` ($> 0$) |
| $\partial_c \alpha$ | `[0.0086491750050379409069, 0.0086491750050379409069]` ($> 0$) |
| $\|\tilde q_1\|$ | `[22.079604456297327713, 22.079604456297327713]` ($> 0$) |
| $\tilde v_1$ | `[28.399825643907029013, 28.399825643907029013]` ($> 0$) |
| $\|\det P\|$ | `[0.1834215070464727562959469, 0.1834215070464727562959469]` ($> 0$) |
| $\max_k \|(F(\xi_0))_k\|$ | $\le 4.475 \times 10^{-70}$ |
| Krawczyk $q = \max_k \sup_{\xi \in B} \sum_\ell \|(I - R\,DF(\xi))_{k\ell}\|$ | $< 3.78994 \times 10^{-24} < 1$ |
| Krawczyk $\max_k h_k / \Delta$ | $< 3.78994 \times 10^{-24} < 1$ |
| $\det(DF(B))$ (independent $5 \times 5$ Leibniz expansion) | `[6.54299949577117363e-16, 6.542999495771175e-16]` ($\not\ni 0$) |
| $L_6(B)$ | `[-0.0000011159605013662701934657225, -0.0000011159605013662701934657202]` ($< 0$) |

Additionally, `run.py` independently certifies over $B$ that
$\det(A) - \operatorname{tr}(A)S$, the characteristic polynomial of $-A$ at
$\mathrm{i}\omega$ and $-\tau$, the implicit Hopf derivative discrepancy,
$(A + \mathrm{i}\omega I)q$, $(A - \tau I)v_{\mathrm{st}}$, $P P^{-1} - I$,
and $\operatorname{Im}(L_1), \dots, \operatorname{Im}(L_6)$ all enclose $0$.

### Zeeman Class 26 Certification Across $B$

With $r = A\mathbf{1}$, $q_i = r_i / a_{ii}$, and axial invasion eigenvalues
$\lambda_{ij} = r_j - a_{ji} q_i$, every sign is strictly bounded away from
zero across $B$ ($\min_{i \ne j} |\lambda_{ij}/r_j| \ge 0.113049964794$):

- $\lambda_{12} \approx +9.4915$, $\lambda_{13} \approx +0.3051$ $\implies$ $E_1$ is a **source** on $\partial\Sigma$.
- $\lambda_{21} \approx -11.8039$, $\lambda_{23} \approx -0.1430$ $\implies$ $E_2$ is a **sink** on $\partial\Sigma$.
- $\lambda_{31} \approx +2.6720$, $\lambda_{32} \approx -1.5008$ $\implies$ $E_3$ is a **saddle** on $\partial\Sigma$.
- Face $x_1 = 0$: $\lambda_{23} < 0, \lambda_{32} < 0$, principal minor $M_{23} \approx -0.3211 < 0$, positive planar equilibrium $Q_1 \approx (0, 2.3828, 0.8271)$ verified to satisfy the face equations with transverse eigenvalue $\mu_1 \approx -1.9776 < 0$ (matching $\det(A)/M_{23}$; `-Q`).
- Face $x_2 = 0$: $\lambda_{13} > 0, \lambda_{31} > 0$, principal minor $M_{13} \approx +0.3674 > 0$, positive planar equilibrium $Q_2 \approx (3.7079, 0, 0.8303)$ verified to satisfy the face equations with transverse eigenvalue $\mu_2 \approx +1.7285 > 0$ (matching $\det(A)/M_{13}$; `+Q`).
- Face $x_3 = 0$: $\lambda_{12} > 0, \lambda_{21} < 0$, minor $M_{12} \approx +0.1423 \ne 0$, so no positive planar equilibrium exists on face $x_3 = 0$.

This is precisely the signature `(1 SRC, 1 SNK, 1 SAD, 1 +Q, 1 -Q, 1 ->)` of
Zeeman class 26 (Zeeman, 1993).

---

## Why This Proves $\ge 6$ Hyperbolic Limit Cycles at a Rational Matrix

By Krawczyk's theorem (Krawczyk, 1969; Rump, 2010; Tucker, 2011), $q < 1$ and
$\max_k h_k < \Delta$ prove existence and uniqueness of a zero
$\xi_* \in \operatorname{int}(B)$ of $F(\xi) = (L_1(\xi), \dots, L_5(\xi)) = 0$
with nonsingular $5 \times 5$ Jacobian $DF(\xi_*)$ along $\mathcal{H}$ (also
verified directly by $0 \notin \det DF(B)$). Combined with $0 \notin L_6(B)$,
the matrix $A_* = A(\xi_*) \in \mathcal{H}$ is a weak focus of exact order
$m = 6$ with $L_6(A_*) < 0$.

By parameter-dependent $C^{2m+4}$ ($C^{16}$) center-manifold reduction (Carr,
1981; Vanderbauwhede, 1989; Kuznetsov, 2004) and the Bautin–Christopher–Rolle
unfolding argument (Bautin, 1954; Roussarie, 1998; Christopher, 2005;
García–Maza–Shafer, 2018; Wang–Shao–Dai, arXiv:2611.29524, Section 2.1):

1. For small $\delta > 0$, matching $L_j(A_\delta)$ to the coefficients of
   $s^{j+1}$ in $Q_\delta(s) = L_6(A_*) s^2 \prod_{k=1}^{5}(s - k\delta)$ for
   $1 \le j \le 5$ via the inverse function theorem on $\mathcal{H}$ forces
   $\dot V|_{W^c_{A_\delta}}$ to alternate strictly in sign across 6 nested
   ovals, yielding $5$ simple positive fixed points of the return map on
   $\mathcal{H}$.
2. Fixing $\delta$ and perturbing $c$ slightly via $\partial_c \alpha > 0$ so
   that $\alpha$ has the sign opposite to the return displacement at the
   innermost oval creates a 6th small positive fixed point near the origin.
3. Because $1 + 2(6) = 13 = 2m + 1$ exhausts the Rolle multiplicity bound on
   the $C^{15}$ return displacement $H_A$, every bifurcating cycle is simple
   and therefore hyperbolic (with second transverse Floquet multiplier
   $\approx \exp(-T_* \operatorname{tr} A_*) < 1$).
4. Because hyperbolic limit cycles, strict positivity $A > 0$, and the strict
   Zeeman class 26 invasion inequalities are all open conditions in
   $\mathbb{R}^{3 \times 3}$, an open neighborhood of the unfolded matrix
   consists of systems in Zeeman class 26 with at least 6 distinct hyperbolic
   limit cycles — and therefore contains infinitely many rational matrices
   $A \in \mathbb{Q}_{>0}^{3 \times 3}$.

---

## Runtime & Reproducibility

In the exact CI Docker sandbox (`python:3.12-slim`, `numpy==2.2.6`,
`mpmath==1.3.0`, pure-Python backend, `--network none`, `--cpus 1`,
`--memory 2g`, `--read-only`, `python -I run.py`), `run.py` completes in
**~1.4 s** (well under the 600 s limit) and writes certificate diagnostics to
`stderr` and `{"interval": ["6", "6"]}` to `stdout`.

## References

- N. N. Bautin, *Amer. Math. Soc. Transl.* **100** (1954), 1–19.
- J. Carr, *Applications of Centre Manifold Theory*, Springer, 1981.
- C. Christopher, in *Differential Equations with Symbolic Computation*, Birkhäuser, 2005, 23–35.
- V. F. Edneral, A. Mahdi, V. G. Romanovski, and D. S. Shafer, *Nonlinear Anal.* **75** (2012), 2614–2622.
- I. A. García, S. Maza, and D. S. Shafer, *J. Differ. Equ.* **265** (2018), 5767–5808.
- R. Krawczyk, *Computing* **4** (1969), 187–201.
- Y. A. Kuznetsov, *Elements of Applied Bifurcation Theory*, 3rd ed., Springer, 2004.
- V. G. Romanovski and D. S. Shafer, *J. Shanghai Normal Univ. (Nat. Sci.)* **43** (2014), 529–544.
- R. Roussarie, *Bifurcation of Planar Vector Fields and Hilbert's Sixteenth Problem*, Birkhäuser, 1998.
- S. M. Rump, *Acta Numer.* **19** (2010), 287–449.
- W. Tucker, *Validated Numerics*, Princeton University Press, 2011.
- A. Vanderbauwhede, in *Dynamics Reported*, Vol. 2, Wiley/Teubner, 1989, 89–169.
- H. A. Wang, Y. Shao, and W. P. Dai, *Nine hyperbolic limit cycles in a three-dimensional competitive Lotka–Volterra system*, preprint arXiv:2611.29524 (2026).
- M. L. Zeeman, *Dyn. Stab. Syst.* **8** (1993), 189–216.
