# Certified $2n - 1 = 999$ Nondegenerate Positive Steady States for the $n = 500$ Sequential Distributive Phosphorylation Network

## Result

We exhibit explicit positive dyadic-rational mass-action rate constants and positive conservation totals for the sequential distributive $n$-site phosphorylation/dephosphorylation network with **$n = 500$** sites ($3{,}000$ reactions, $1{,}503$ chemical species, $3$ linear conservation laws), and rigorously certify that the resulting stoichiometric compatibility class contains **$N = 2n - 1 = 999$ distinct, strictly positive, nondegenerate steady states**—attaining the Wang–Sontag (2008) theoretical upper bound.

This builds directly on the tropical/dyadic parametrization lineage in **#255 (`dr-jun-1`, $n = 100, N = 199$)**, **#106 (`sobrien032-10`)**, **#101 (`AkiRA-COM-FP-1`)**, and **#94 (`chambersmason-1`)**, scaling the certified construction fivefold to $n = 500$ ($N = 999$) using a self-contained, zero-floating-point, outward-rounded dyadic interval arithmetic verifier (`PREC = 112` bits, Python 3.12 standard library only).

---

## 1. Network Equations and Exact Steady-State Parametrization

The network has $3n + 3$ species—free kinase $E$, free phosphatase $F$, substrate phosphoforms $S_0, \dots, S_n$, kinase–substrate complexes $ES_0, \dots, ES_{n-1}$, and phosphatase–substrate complexes $FS_1, \dots, FS_n$—and $6n$ mass-action reactions for $i = 0, \dots, n - 1$:

$$S_i + E \underset{k_{\mathrm{off},i}}{\overset{k_{\mathrm{on},i}}{\rightleftharpoons}} ES_i \xrightarrow{k_{\mathrm{cat},i}} S_{i+1} + E, \qquad S_{i+1} + F \underset{\ell_{\mathrm{off},i}}{\overset{\ell_{\mathrm{on},i}}{\rightleftharpoons}} FS_{i+1} \xrightarrow{\ell_{\mathrm{cat},i}} S_i + F,$$

subject to the three conservation laws:

$$C_E = E + \sum_{i=0}^{n-1} ES_i = E_{\mathrm{tot}}, \qquad C_F = F + \sum_{i=0}^{n-1} FS_{i+1} = F_{\mathrm{tot}}, \qquad C_S = \sum_{i=0}^{n} S_i + \sum_{i=0}^{n-1} (ES_i + FS_{i+1}) = S_{\mathrm{tot}}.$$

Given positive dyadic constants $P_0 = 1, P_1, \dots, P_n > 0$ and $a_i, b_i > 0$ ($i = 0, \dots, n - 1$), we set the $6n$ positive rational rate constants to:

$$k_{\mathrm{on},i} = \frac{2 a_i b_i}{P_i}, \quad k_{\mathrm{off},i} = k_{\mathrm{cat},i} = b_i, \qquad \ell_{\mathrm{on},i} = \frac{2 a_i b_i}{P_{i+1}}, \quad \ell_{\mathrm{off},i} = \ell_{\mathrm{cat},i} = a_i.$$

At steady state, $\dot{ES}_i = 0$ and $\dot{FS}_{i+1} = 0$ give $ES_i = \frac{a_i}{P_i} S_i E$ and $FS_{i+1} = \frac{b_i}{P_{i+1}} S_{i+1} F$. The $n$ net flux balances $k_{\mathrm{cat},i} ES_i = \ell_{\mathrm{cat},i} FS_{i+1}$ reduce to $S_{i+1}/P_{i+1} = (E/F)(S_i/P_i)$. Setting $u = E/F > 0$, induction gives the exact positive parametrization:

$$S_i = P_i u^i S_0 \;\; (0 \le i \le n), \qquad ES_i = a_i u^i E S_0, \qquad FS_{i+1} = b_i u^i E S_0 \;\; (0 \le i \le n - 1).$$

---

## 2. Explicit Dyadic Schedule and Telescoping Elimination

For even $n = 2m \ge 4$ ($m = 250$), we define exact integer exponents with constants $\mathrm{STEP} = 12$, $D_1 = 10$, $D_2 = 5$, $P_{\mathrm{last}} = 5$, and $\mathrm{EPS\_POW} = 20$:

1. **Sequence $G_i = 2^{g_i}$**:
   $$\Delta g = \big[(2k - 1)\cdot 12,\; (2k - 1)\cdot 12\big]_{k = m - 1}^{1} \mathbin{\Vert} [0], \qquad g_0 = -24(m - 1), \qquad g_{i+1} = g_i + \Delta g_i.$$
2. **Telescoping shifts $T_i = 2^{t_i}$**:
   $$t_i = g_i - \begin{cases} 10 & i \text{ even}, \\ 5 & i \text{ odd}, \end{cases} \quad (0 \le i \le n - 2), \qquad T_{-1} = T_{n-1} = 0.$$
   Then $a_i = G_i - T_{i-1} > 0$ and $b_i = G_i - T_i > 0$ satisfy the exact polynomial telescoping identity:
   $$A(u) - u B(u) = (1 - u) G(u),$$
   where $A(u) = \sum_{i=0}^{n-1} a_i u^i$, $B(u) = \sum_{i=0}^{n-1} b_i u^i$, and $G(u) = \sum_{i=0}^{n-1} G_i u^i$. The script `run.py` verifies this identity coefficient-by-coefficient in exact integer arithmetic for all $0 \le i \le n$.
3. **Substrate weights $P_i = 2^{p_i}$ and totals**:
   $$p_0 = 0, \qquad p_i = g_i + 24(m - 1) + 9 + 12(i - 1) \;\; (1 \le i \le n - 2),$$
   $$p_{n-1} = g_{n-1} + 24(m - 1) + 9 + 12(n - 3), \qquad p_n = p_{n-1} + 5,$$
   $$F_{\mathrm{exp}} = p_{n-1} - g_{n-1} + 24, \qquad F_{\mathrm{tot}} = 2^{F_{\mathrm{exp}}}, \qquad E_{\mathrm{tot}} = (1 - 2^{-20}) F_{\mathrm{tot}}, \qquad S_{\mathrm{tot}} = 2 F_{\mathrm{tot}}.$$

Defining $Q(u) = \sum_{i=0}^{n} P_i u^i$, $H(u) = F_{\mathrm{tot}} A(u) - E_{\mathrm{tot}} B(u)$, and $N(u) = E_{\mathrm{tot}} - u F_{\mathrm{tot}}$, solving $C_E = E_{\mathrm{tot}}$ and $C_F = F_{\mathrm{tot}}$ uniquely yields, whenever $u \in (0, 1 - 2^{-20})$ and $H(u) > 0$:

$$S_0(u) = \frac{N(u)}{u H(u)}, \qquad F(u) = \frac{H(u)}{(1 - u) G(u)}, \qquad E(u) = u F(u).$$

Substituting into $C_S - C_E - C_F = S_{\mathrm{tot}} - E_{\mathrm{tot}} - F_{\mathrm{tot}} = 2^{F_{\mathrm{exp}} - 20}$ produces the cancellation-free scalar steady-state equation:

$$R(u) := S_0(u) Q(u) - (E(u) + F(u)) - 2^{F_{\mathrm{exp}} - 20} = 0.$$

---

## 3. Exact Nondegeneracy (Jacobian Determinant Reduction)

Let $x = (S_0, E, F) \in \mathbb{R}_{>0}^3$ and $y = (S_1, \dots, S_n, ES_0, \dots, ES_{n-1}, FS_1, \dots, FS_n) \in \mathbb{R}_{>0}^{3n}$. The $3n$ independent mass-action steady-state equations $f(x, y) = 0$ ($\dot{ES}_i = 0$, $\dot{FS}_{i+1} = 0$, and $J_i = b_i ES_i - a_i FS_{i+1} = 0$) span the $3n$-dimensional stoichiometric subspace. Eliminating $ES_i$ and $FS_{i+1}$ gives a lower-bidiagonal Jacobian in $(S_1, \dots, S_n)$ with strictly negative diagonal entries $-\frac{a_i b_i}{P_{i+1}} F$, so $\det(D_y f) \neq 0$ everywhere on $\mathbb{R}_{>0}^{3n+3}$.

By the Schur complement identity for the augmented $(3n + 3) \times (3n + 3)$ Jacobian (whose nonsingularity is equivalent to nonsingularity of the mass-action Jacobian restricted to the stoichiometric compatibility class), the steady state is nondegenerate if and only if $\det \frac{\partial (C_E, C_F, C_S)}{\partial (S_0, E, F)} \neq 0$. Transforming $(S_0, E, F) \mapsto (S_0, u, F)$ (Jacobian $F > 0$) and applying the Schur complement along the curve $(S_0(u), u, F(u))$ gives the exact identity:

$$\det \frac{\partial (C_E, C_F, C_S)}{\partial (S_0, E, F)} = -u (1 - u) G(u) R'(u).$$

Since $u \in (0, 1 - 2^{-20})$ implies $u (1 - u) G(u) > 0$, certifying $0 \notin R'([a_k, b_k])$ simultaneously proves both uniqueness of the root in $[a_k, b_k]$ and nonsingularity of the full $1{,}500 \times 1{,}500$ restricted stoichiometric Jacobian.

---

## 4. Verification Method and Outward-Rounded Error Bounds

`run.py` implements an exact outward-rounded dyadic interval class `DBox` representing $[m_{\mathrm{lo}} \cdot 2^{e_{\mathrm{lo}}},\; m_{\mathrm{hi}} \cdot 2^{e_{\mathrm{hi}}}]$ with arbitrary-precision Python integers (no IEEE-754 floats anywhere). Every addition, subtraction, multiplication, and division rounds the lower endpoint down via exact integer floor shifts (`>>`) and the upper endpoint up via exact integer ceiling shifts (`-((-m) >> s)`), capping mantissa length at `PREC = 112` bits while keeping exponents unbounded.

For $n = 500$, `run.py`:
1. Verifies positivity of all $a_i, b_i$ (hence all $3{,}000$ rate constants and $3$ totals) and checks $A(u) - u B(u) = (1 - u) G(u)$ exactly for all $i = 0, \dots, 500$.
2. Constructs a strictly increasing dyadic probe grid in $(0, 1 - 2^{-20})$ around each tropical center $c_k = -(2k - 1)\cdot 12$ ($k = 249, \dots, 1$) plus the leftmost and two rightmost roots, and certifies exact nonzero signs of $R(u)$ at every probe, yielding exactly $2n - 1 = 999$ sign-change brackets.
3. Refines each bracket $[a_k, b_k]$ by exact dyadic bisection until the outward-rounded interval enclosure verifies $H([a_k, b_k]) > 0$, $S_0([a_k, b_k]) > 0$, $E([a_k, b_k]) > 0$, $F([a_k, b_k]) > 0$, and $0 \notin R'([a_k, b_k])$ with $\operatorname{sign}(R')$ matching the endpoint sign change.
4. Verifies pairwise disjointness ($b_k \le a_{k+1}$) of all $999$ certified open brackets $(a_k, b_k)$, completing the proof of $N = 999$ distinct nondegenerate positive steady states.
