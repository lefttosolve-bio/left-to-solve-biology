# Six simultaneous limit cycles (global) and boundary codimension-5 foci in the power-incidence SIRS/SIR model

**Research note for maintainer review.** 29 December 2026 · `Magicalliuning`.

Problem: [sirs-power-incidence-hopf-cyclicity-six](https://lefttosolve.com/biology/p/sirs-power-incidence-hopf-cyclicity-six).
Reference: Pei Yu, Wanyue Tang & Yanni Zeng, [arXiv:2609.38874v1](https://arxiv.org/abs/2609.38874v1).

> **Scope and honesty note.** This is a **note-only contribution** for human review; no automated counterexample to Conjecture 5.9 is claimed and no `evidence/` interval is submitted. Local small-amplitude Hopf cyclicity around the positive equilibrium in strict Case (A) is **5** (Conjecture 5.9 holds, proved in open PRs #405 and #500 and desk #5104), and in strict Case (B) is **4** (proved in open PR #494, desk #4903, and `0thomas-2.md`). This note proves a **strictly stronger global result** and resolves two epidemiological boundary strata left unexamined in those submissions.

---

## Main Results

Consider the SIRS epidemic model with power-law incidence $k I^p S/(1+\alpha I^q)$ ($p>0$, $q\ge 0$, $\alpha\ge 0$), eq. (3)–(4) of Yu–Tang–Zeng [arXiv:2609.38874v1]:
$$
\dot S = \Lambda - \frac{kI^p S}{1+\alpha I^q} - dS + \delta R,\qquad
\dot I = \frac{kI^p S}{1+\alpha I^q} - (d+\mu)I,\qquad
\dot R = \mu I - (d+\delta)R,
$$
reduced on its invariant plane ($S+I+R=\Lambda/d$ for $d>0$, or $S+I+R=C>0$ for $d=0$) via eq. (6)–(8) and (12)–(13) to
$$
\dot x = \frac{K x^p}{1+B_H x^q}(N - x - s y) - r x,\qquad \dot y = x - y,\qquad K = \frac{r(1+B_H)}{N-1-s},
$$
so that $E_1=(1,1)$ is an exact positive equilibrium whenever $N>1+s$. Here $0<s<r<s+1$ corresponds to strict SIRS ($\mu,d,\delta>0$), $r=s+1$ to permanent-immunity SIR ($\delta=0,\,\mu,d>0$, isomorphic to the classic 2D $(S,I)$ SIR model), and $r=s$ to closed constant-population SIRS ($d=0,\,\mu,\delta>0$, rescaled by $t\prime=\delta t$, $I=CX$, $R=C(\mu/\delta)Y$).

### Theorem 1 (At least six simultaneous global limit cycles — certified directly from the ODE)

In all three realizations — **strict SIRS** ($0<s<r<s+1$, perturbed from the strict Case (A) order-5 weak focus at $A=103/250$), **permanent-immunity SIR** ($\delta=0$, $r=s+1$), and **closed constant-population SIRS** ($d=0$, $r=s$) — there exist explicit 28-digit rational parameters $(p,q,s,r,N,B_H)$ (with exact $K=r(1+B_H)/(N-1-s)$) for which the model possesses **at least six pairwise-distinct nested limit cycles** strictly inside the open biological simplex $\Omega = \{I>0, R>0, I+R<\Lambda/d\}$ (or $I+R<C$ when $d=0$).

This occurs because the exact order-5 stable weak focus $E_1$ ($V_1=\dots=V_4=0$, $V_5<0$) already lies strictly inside a **large hyperbolic unstable outer limit cycle** $\Gamma_6$ crossing $\{y=1, x>1\}$ at $u^*=\log x^*\approx 1.314$ ($x^*\approx 3.723$, $P\prime(u^*)-1\approx +1.8\times 10^{-7}$). Unfolding $E_1$ creates five small nested limit cycles while $\Gamma_6$ persists outside them. Importantly, `certify_6cycles.py` certifies all six cycles **directly from the ODE with zero reliance on normal forms, Bautin formulas, or PR #500**.

| Model | $p$ | $q$ | $s$ | $r$ | $N$ | $B_H$ |
|---|---|---|---|---|---|---|
| Strict SIRS ($0<s<r<s+1$) | `1.027373598739446810572195752` | `3.285472495904831167057250317` | `61.59223626379332161403813272` | `62.1794058141268520202300471` | `151.3337183480324549044764977` | `0.000006822902225443774235295190736` |
| Permanent-immunity SIR ($\delta=0, r=s+1$) | `1.027368229923366852643253049` | `3.285515879019578691278641934` | `61.36204800815914616739805885` | `62.36204800815914616739805885` | `150.7767000565907079774537748` | `0.000006846324414755106254367943791` |
| Closed SIRS ($d=0, r=s$) | `1.027381219694997989092403433` | `3.285410910180181998820604319` | `61.92195503378055459861706732` | `61.92195503378055459861706732` | `152.1315845209696568303019443` | `0.000006789628914549727269678049817` |

*(For the strict SIRS witness, setting $d+\delta=1$ and $\Lambda/d=N$ gives strictly positive dimensional rates $d\approx 0.5872$, $\delta\approx 0.4128$, $\mu\approx 61.5922$, $\Lambda=dN\approx 88.8585$, $k=K\approx 0.7007$, $\alpha=B_H$. Note that the perturbed point has $\operatorname{tr}(J(E_1))\approx +1.81\times 10^{-15}>0$ and lies just off the Hopf surface; the nearby unperturbed Hopf point is strictly inside Case (A) with $U_1\approx -1.153<0$, $U_2\approx +0.0116>0$, $L\approx +0.0076>0$.)*

### Theorem 2 (Boundary strata $L=0$ and $U_2=0$: order-5 weak foci with local Hopf cyclicity 5)

Along the 1-parameter codimension-5 weak-focus curve $\mathcal{C}_5=\{g=W_1=W_2=0\}$ passing through the PR #500 witness ($A=103/250$, $r-s\approx 0.6048$), the difference $r-s$ crosses both $1$ (the lower Case (A) boundary $L=0$, permanent-immunity SIR $\delta=0$) and $0$ (the upper Case (A) boundary $U_2=0$, closed SIRS $d=0$) transversely while keeping $U_1<0$ and $W_3<0$.

Companion script `certify_order5_boundaries.py` certifies, inside $\varepsilon=10^{-24}$ boxes using exact `Fraction` preconditioning and outward-rounded centered-form MVT Poincaré–Miranda + strict row diagonal dominance:
- **Permanent-immunity SIR ($\delta=0, r=s+1, L=0$)**: unique simple zero of $(g, W_1, W_2, h_{rs})$ in $(R, B, A, z)$ with invertible $4\times 4$ Jacobian, $-W_3 \ge 0.809895$, $U_1 \le -1.15578$, $p \approx 1.0273025$, $q \approx 3.2849272$.
- **Closed SIRS ($d=0, r=s, U_2=0$)**: unique simple zero of $(g, W_1, W_2, h_{rs})$ in $(R, B, A, z)$ with invertible $4\times 4$ Jacobian, $-W_3 \ge 0.809639$, $U_1 \le -1.14815$, $p \approx 1.0273154$, $q \approx 3.2848228$.

Because the exact exclusion of $V_1=\dots=V_5=0$ in PR #500 uses only $0<R,A<1$, $B>0$, and $m\ge n>0$ (including both $m=n$ and $m=n+1$), and the remaining two unfolding directions satisfy $\partial(\operatorname{tr})/\partial r = 1/m_0 > 0$ and $\partial(\text{cubic})/\partial w = v/(S+v) > 0$ at fixed $r-s$, both 5-parameter boundary models (SIR with $\delta=0$ and closed SIRS with $d=0$) retain **local Hopf cyclicity 5** (subject to the PR #500 Liénard reduction and exclusion) — and by Theorem 1 each has **at least 6 global limit cycles**.

*(Remark on the scope of `certify_order5_boundaries.py`: it certifies invertibility of the $4\times 4$ Jacobian of $(g, W_1, W_2, h_{rs})$ w.r.t. $(R, B, A, z)$, strict separation $U_1<0$ from the Case (A)/(B) seam, and $-W_3>0$. Note that $L=0$ and $U_2=0$ sit on the boundary of strict Case (A), so only $U_1<0$ is strict there. An independent 120-digit Lyapunov-function check on ODE (13) confirmed $v_5 \approx -5.31\times 10^{-10}<0$ at SIR and $v_5 \approx -5.23\times 10^{-10}<0$ at closed SIRS.)*

---

## Proof Summary for Theorem 1 (`certify_6cycles.py`)

1. **Real-analytic log coordinates.** Set $u = \log x$ (diffeomorphic from $\{x>0\}$ to $\mathbb{R}$). The reduced system becomes
   $$
   \dot u = \frac{K e^{(p-1)u}(N - e^u - sy)}{1 + B_H e^{qu}} - r,\qquad \dot y = e^u - y.
   $$
   Since $1 + B_H e^{qu} > 1$ everywhere, the vector field is **real-analytic on all of $\mathbb{R}^2$**, even for non-integer $p, q$. Each witness uses exact `Fraction`-to-`mpmath.iv` enclosures, exact `r == s + 1` / `r == s` assertions, and exact $K = r(1+B_H)/(N-1-s)$ so $E_1=(u=0, y=1)$ is exact.

2. **Validated Lohner-QR order-20 Taylor integration (`mpmath.iv`, `dps = 55`).**
   - At each step from $Z_0 = c + Q r$ (exact point center $c$, exact point near-orthogonal $Q$, interval $r \ni 0$), we verify the Picard–Lindelöf rough enclosure $Z_0 + [0, h] f(\widetilde Z) \subset \operatorname{int}(\widetilde Z)$ and verify the entire box $\widetilde Z$ lies inside the open biological simplex $\{y>0,\, N - e^u - sy > 0\}$.
   - We compute degree-20 Taylor coefficients at $c$, exact degree-21 Lagrange remainder on $\widetilde Z$, and the exact variational Jacobian on $\operatorname{conv}(Z_0 \cup \{c\})$ (via `iv_hull(Z0, c)`, ensuring the Mean Value Theorem premise holds on every step). Center propagation absorbs $\operatorname{mid}(\text{rem})$ and recenters if needed so $0 \in r$ is asserted on every step.
   - All four entries of the variational Taylor recurrence are cross-checked against central finite differences at startup.

3. **Single-turn winding and first transverse return.** On the section $\Sigma = \{u>0, y=1\}$ (where $\dot y = e^u - 1 > 0$), each of the 7 orbits at $u_k \in \{0.04, 0.13, 0.24, 0.37, 0.52, 1.00, 1.15\}$ is certified to leave upward ($\dot y > 0$ on $\widetilde Z_0$), stay in $\{y>1\} \cup \{u<0\}$ until entering $\{u<0, y<1\}$, stay in $\{y<1\} \cup \{u<0\}$ until the crossing step where $y$ increases strictly from $<1$ to $>1$ with $u>0$ and $\dot y>0$ on $\widetilde Z$, and enclose the unique root $t^* \in [0, h]$ and return value $P(u_k)$.

4. **Nested Jordan curves, Poincaré–Bendixson, and isolation.** For every model, the certified enclosures of $P(u_k) - u_k$ strictly alternate **`+ - + - + - +`** (widths $\le 4.1\times 10^{-35}$, at least **17 orders of magnitude** narrower than the smallest margin $2.4\times 10^{-17}$), and the segments $I_k = [\min(u_k, P(u_k)), \max(u_k, P(u_k))]$ are strictly pairwise disjoint. Since $J_k = \gamma_k \cup I_k$ has winding number $+1$ around $E_1$, $\dot y > 0$ on $I_k$ pushes **outward** when $P(u_k) > u_k$ (even $k$) and **inward** when $P(u_k) < u_k$ (odd $k$). Hence $\overline{\operatorname{int}(J_k)} \subset \operatorname{int}(J_{k+1})$, and the 6 disjoint closed annuli $A_j = \overline{\operatorname{int}(J_j)} \setminus \operatorname{int}(J_{j-1})$ alternate positively and negatively invariant. Because $J_6$ lies in the convex open simplex $\Omega$, so does $\overline{\operatorname{int}(J_6)}$. By branch-and-bound in `mpmath.iv`, $E_1$ is the unique equilibrium with $u \in [u_{\min}, u_{\max}]$ (for $u \ge \log(N/(1+s))$, $g(u) \le -r < 0$ trivially). Thus each $A_j$ is equilibrium-free and contains a periodic orbit $\Gamma_j \subset \operatorname{int}(A_j)$ by Poincaré–Bendixson. Because $P(u_k) \ne u_k$, no periodic orbit meets any $J_k$, and no period annulus can lie inside $A_j$ (a boundary point of a maximal period annulus would be a non-fixed point of the real-analytic Poincaré map accumulating on a periodic orbit, contradicting the identity theorem). Hence each $\Gamma_j$ is an isolated periodic orbit — giving **6 pairwise-distinct nested limit cycles** in $\Omega$.

---

## Verification & Independent Cross-Checks

1. **Cold-start adversarial audit:** An independent zero-context audit caught a formal MVT premise bug in an earlier draft of `certify_6cycles.py` (`c` drifting outside `Z_0` when `mid(rem)` was not absorbed). After fixing both `c_next` absorption/recentering and evaluating `taylor_with_var` on `iv_hull(Z0, c)` (plus adding strict assertions on every step), the second-pass audit confirmed `certify_6cycles.py` is **SOUND** with zero remaining bugs, and confirmed `certify_order5_boundaries.py` after switching `off` to outward-rounded `mp.iv`.
2. **Independent raw 3D ODE check (`mpmath.odefun`, `dps=32`, `tol=1e-22`, zero shared code):** Direct integration of Yu–Tang–Zeng eq. (3) in $(S, I, R)$ (no plane elimination, no log coordinates, no Taylor recurrence) at `u = 0.04, 0.52, 1.15` for all 3 models matched `certify_6cycles.py` to all 10 printed significant digits with $|S+I+R-N| = 0.0$ (e.g., Strict SIRS `u=0.04`: `+2.424386864e-17`, `T = 0.9677944021`). `scipy DOP853` in original $(I, R)$ eq. (4) likewise matched all 21 return times `T` to 8 digits and outer displacements at `u = 1.00, 1.15` (`-2.6265e-10` vs `-2.6269e-10`, `+1.8811e-10` vs `+1.8820e-10`).
3. **Runtime:** Pure Python 3.12 + `mpmath` (`biology_requirements.txt`), no network, single core: `certify_6cycles.py` runs in ~126 s; `certify_order5_boundaries.py` runs in ~3 s.

### Expected output of `certify_6cycles.py`

```text
Variational Taylor recurrence cross-checked.

=== Strict SIRS (0 < s < r < s+1, all rates positive) ===
  K in [0.700685052782, 0.700685052782], tr(E1)~1.80715e-15, det(E1)~42.156465
  u=0.04 -> du in [2.424386864e-17, 2.424386864e-17] (+, width=5.98e-36, steps=89, T~0.9677944)
  u=0.13 -> du in [-6.565962458e-17, -6.565962458e-17] (-, width=9.94e-36, steps=115, T~0.96857101)
  u=0.24 -> du in [3.098753837e-16, 3.098753837e-16] (+, width=1.03e-35, steps=135, T~0.97073708)
  u=0.37 -> du in [-2.456148886e-15, -2.456148886e-15] (-, width=1.35e-35, steps=154, T~0.97522173)
  u=0.52 -> du in [3.628904607e-14, 3.628904607e-14] (+, width=1.53e-35, steps=173, T~0.9833627)
  u=1.00 -> du in [-2.626946117e-10, -2.626946117e-10] (-, width=1.39e-35, steps=230, T~1.0381138)
  u=1.15 -> du in [1.881977794e-10, 1.881977794e-10] (+, width=1.79e-35, steps=249, T~1.0675307)
  CERTIFIED: 6 distinct nested limit cycles in open Omega; unique eq on x in [0.158197, 3.16264], y_min>=0.772528, (N-x-sy)_min>=75.8143 (41.7s)

=== Permanent-immunity SIR (delta=0, r=s+1) ===
  K in [0.705340953271, 0.705340953271], tr(E1)~1.81846e-15, det(E1)~42.280869
  u=0.04 -> du in [2.436129032e-17, 2.436129032e-17] (+, width=5.80e-36, steps=89, T~0.96636957)
  u=0.13 -> du in [-6.591334166e-17, -6.591334166e-17] (-, width=9.58e-36, steps=115, T~0.96714504)
  u=0.24 -> du in [3.117381304e-16, 3.117381304e-16] (+, width=1.07e-35, steps=135, T~0.96930793)
  u=0.37 -> du in [-2.466426571e-15, -2.466426571e-15] (-, width=1.29e-35, steps=154, T~0.97378596)
  u=0.52 -> du in [3.646766723e-14, 3.646766723e-14] (+, width=4.10e-35, steps=173, T~0.98191493)
  u=1.00 -> du in [-2.64111851e-10, -2.64111851e-10] (-, width=1.40e-35, steps=230, T~1.0365863)
  u=1.15 -> du in [1.876463968e-10, 1.876463968e-10] (+, width=1.09e-35, steps=249, T~1.0659613)
  CERTIFIED: 6 distinct nested limit cycles in open Omega; unique eq on x in [0.158206, 3.16255], y_min>=0.772802, (N-x-sy)_min>=75.5561 (42.1s)

=== Closed SIRS (d=0, r=s, constant population) ===
  K in [0.694122101132, 0.694122101132], tr(E1)~1.79121e-15, det(E1)~41.981106
  u=0.04 -> du in [2.408180137e-17, 2.408180137e-17] (+, width=5.72e-36, steps=89, T~0.96981358)
  u=0.13 -> du in [-6.515917405e-17, -6.515917405e-17] (-, width=9.46e-36, steps=115, T~0.9705918)
  u=0.24 -> du in [3.081528855e-16, 3.081528855e-16] (+, width=1.02e-35, steps=135, T~0.9727624)
  u=0.37 -> du in [-2.438140332e-15, -2.438140332e-15] (-, width=1.48e-35, steps=154, T~0.97725642)
  u=0.52 -> du in [3.604652885e-14, 3.604652885e-14] (+, width=1.60e-35, steps=173, T~0.98541441)
  u=1.00 -> du in [-2.606916542e-10, -2.606916542e-10] (-, width=1.38e-35, steps=230, T~1.0402787)
  u=1.15 -> du in [1.889686164e-10, 1.889686164e-10] (+, width=1.12e-35, steps=249, T~1.0697548)
  CERTIFIED: 6 distinct nested limit cycles in open Omega; unique eq on x in [0.158263, 3.16277], y_min>=0.772141, (N-x-sy)_min>=76.1842 (42.3s)

ALL THREE 6-LIMIT-CYCLE CERTIFICATES PASSED in 126.0s
{"global_limit_cycles_lower_bound": 6, "models_certified": 3}
```

### Expected output of `certify_order5_boundaries.py`

```text
CERTIFIED [Permanent-immunity SIR (delta=0, r=s+1, L=0)]: unique simple order-5 focus in eps=1e-24 box! -W3 >= 0.809895, U1 <= -1.15578, p in [1.0273025, 1.0273025], q in [3.2849272, 3.2849272], det(J) nonzero (diagonal dominance).
CERTIFIED [Closed SIRS (d=0, r=s, U2=0)]: unique simple order-5 focus in eps=1e-24 box! -W3 >= 0.809639, U1 <= -1.14815, p in [1.0273154, 1.0273154], q in [3.2848228, 3.2848228], det(J) nonzero (diagonal dominance).
```

---

## Relation to Prior Work & Attribution

* **Yu, Tang & Zeng** ([arXiv:2609.38874v1](https://arxiv.org/abs/2609.38874v1)): formulated the model, proved local codimension-5 Hopf bifurcation (5 small limit cycles), and stated Conjecture 5.9 (strict Case (A)).
* **PR #405 (`0thomas`), desk #4818/#4905 (`sturdy4days`), desk #5104 (`tgg6956g2z-bot`), PR #500 (`xor2k`)**: established and independently verified that local Hopf cyclicity in strict Case (A) is **5** (and PR #500's exclusion applies on all of $0<R,A<1$, $B>0$, $m\ge n>0$). Our boundary codimension-5 witness curve builds on PR #500's Liénard focus polynomials $(g, W_1, W_2, W_3)$.
* **PR #494 (`keiichisince1986-bot`), desk #4903 (`sturdy4days`), `0thomas-2.md`**: proved local Hopf cyclicity in strict Case (B) is **4**, and $Q_5=Q_7=0\implies Q_9<0$ on $\xi(g+1)\ge aD$.
* **New in this note:** (1) Certified **6 simultaneous nested global limit cycles** (5 small + 1 large outer unstable cycle) in strict SIRS, permanent-immunity SIR ($\delta=0$), and closed SIRS ($d=0$), directly from the ODE in `mpmath.iv`; (2) certified codimension-5 weak foci with nonsingular $4\times 4$ boundary Jacobian on $L=0$ (SIR, $\delta=0$) and $U_2=0$ (closed SIRS, $d=0$).

---

## Standalone Sources

### `certify_6cycles.py`

SHA-256: `079f2b8b21d709200920add44f3f11db6c578998be381dd146cf6f07c8ca3d34` (Python 3.12 + `mpmath`, assertions required).

```python
#!/usr/bin/env python3
"""
Self-contained rigorous interval-arithmetic certificate (Python 3.12 + mpmath only)
proving SIX SIMULTANEOUS DISTINCT NESTED LIMIT CYCLES in three realizations of
the Yu-Tang-Zeng (arXiv:2609.38874) power-law incidence SIRS model:
  1. Strict Case (A)-perturbed SIRS (0 < s < r < s+1, all dimensional rates > 0)
  2. Permanent-immunity SIR (delta = 0, r = s + 1, exact 2D (S,I) ODE)
  3. Closed SIRS (d = 0, r = s, constant population, exact 2D (I,R) ODE)

Method:
  Log-coordinate u = log(x) makes the planar vector field real-analytic on R^2:
      du/dt = K * exp((p-1)*u) * (N - exp(u) - s*y) / (1 + B*exp(q*u)) - r
      dy/dt = exp(u) - y
  with K = r*(1+B)/(N-1-s) so E1 = (0, 1) is an exact equilibrium.
  For each witness, 7 exact rational points 0 < u_0 < ... < u_6 on Sigma = {u>0, y=1}
  are integrated via a validated Lohner-QR order-20 Taylor ODE integrator (degree-21
  Lagrange remainder) in mpmath.iv (Picard-Lindelof a priori rough enclosure + exact
  Lagrange remainder + mean-value variational map evaluated on hull(Z_0, c) with 0 in r_box).
  We rigorously verify:
    (a) strict admissibility of all parameters (and exact r=s+1 or r=s where claimed);
    (b) exact single CCW revolution around E1 and first transverse return to Sigma;
    (c) strict alternating signs + - + - + - + of P(u_k) - u_k;
    (d) pairwise disjointness max(u_k, P(u_k)) < min(u_{k+1}, P(u_{k+1}));
    (e) uniqueness of equilibrium E1 on [u_min, u_max] containing all 7 orbits.
  By Jordan curve nesting and Poincare-Bendixson on the 6 disjoint alternating
  positively/negatively invariant equilibrium-free annuli, each open annulus contains
  a periodic orbit. Since the vector field is real-analytic on all of R^2 (1 + B*exp(q*u) > 1
  even for non-integer p, q) and no periodic orbit touches any boundary curve J_k (because
  P(u_k) != u_k), each periodic orbit is isolated (a genuine limit cycle): any period annulus
  inside an equilibrium-free closed annulus would have a non-fixed boundary point accumulating
  on a periodic orbit (impossible by the identity theorem for the analytic Poincare map).
"""
from fractions import Fraction
import json
import sys
import time
from mpmath import iv, mp

DPS = 55
ORDER = 20

# Exact rational witness specifications (28-digit exact decimal strings).
# K is defined exactly as r*(1+Bh)/(N-1-s) so E1 = (x=1, y=1) [i.e. (u=0, y=1)] is exact.
WITNESSES = [
    {
        "name": "Strict SIRS (0 < s < r < s+1, all rates positive)",
        "kind": "sirs",
        "p": "1.027373598739446810572195752",
        "q": "3.285472495904831167057250317",
        "s": "61.59223626379332161403813272",
        "r": "62.1794058141268520202300471",
        "N": "151.3337183480324549044764977",
        "Bh": "0.000006822902225443774235295190736",
        "us": ["0.04", "0.13", "0.24", "0.37", "0.52", "1.00", "1.15"],
    },
    {
        "name": "Permanent-immunity SIR (delta=0, r=s+1)",
        "kind": "sir",
        "p": "1.027368229923366852643253049",
        "q": "3.285515879019578691278641934",
        "s": "61.36204800815914616739805885",
        "r": "62.36204800815914616739805885",
        "N": "150.7767000565907079774537748",
        "Bh": "0.000006846324414755106254367943791",
        "us": ["0.04", "0.13", "0.24", "0.37", "0.52", "1.00", "1.15"],
    },
    {
        "name": "Closed SIRS (d=0, r=s, constant population)",
        "kind": "closed_sirs",
        "p": "1.027381219694997989092403433",
        "q": "3.285410910180181998820604319",
        "s": "61.92195503378055459861706732",
        "r": "61.92195503378055459861706732",
        "N": "152.1315845209696568303019443",
        "Bh": "0.000006789628914549727269678049817",
        "us": ["0.04", "0.13", "0.24", "0.37", "0.52", "1.00", "1.15"],
    },
]


def frac_to_iv(s):
    f = Fraction(s)
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


def mid_pt(x):
    """Return a point iv.mpf inside interval x."""
    m = (mp.mpf(x.a) + mp.mpf(x.b)) / 2
    r = iv.mpf(m)
    assert x.a <= r.a and r.b <= x.b
    return r


def iv_hull(a, b):
    return iv.mpf([min(a.a, b.a), max(a.b, b.b)])


def iv_subset_strict(inner, outer):
    return inner.a > outer.a and inner.b < outer.b


def iv_inflate(x, frac):
    w = x.b - x.a
    if w == 0:
        w = iv.mpf("1e-60").b
    pad = w * frac
    return iv.mpf([x.a - pad, x.b + pad])


def iv_inv_2x2(M):
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    assert det.a > 0 or det.b < 0, f"Singular 2x2 matrix: det={det}"
    return [[M[1][1] / det, -M[0][1] / det], [-M[1][0] / det, M[0][0] / det]]


def iv_mat_mul(A, B):
    return [
        [A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)]
        for i in range(2)
    ]


def iv_mat_vec(A, v):
    return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]


def make_orth_mid(M):
    """Construct an invertible point 2x2 matrix near Gram-Schmidt of mid(M)."""
    a00 = (mp.mpf(M[0][0].a) + mp.mpf(M[0][0].b)) / 2
    a10 = (mp.mpf(M[1][0].a) + mp.mpf(M[1][0].b)) / 2
    a01 = (mp.mpf(M[0][1].a) + mp.mpf(M[0][1].b)) / 2
    a11 = (mp.mpf(M[1][1].a) + mp.mpf(M[1][1].b)) / 2
    n0 = mp.sqrt(a00 * a00 + a10 * a10)
    if n0 == 0:
        return [[iv.mpf(1), iv.mpf(0)], [iv.mpf(0), iv.mpf(1)]]
    q00, q10 = a00 / n0, a10 / n0
    dot = q00 * a01 + q10 * a11
    b01, b11 = a01 - dot * q00, a11 - dot * q10
    n1 = mp.sqrt(b01 * b01 + b11 * b11)
    if n1 == 0:
        return [[iv.mpf(1), iv.mpf(0)], [iv.mpf(0), iv.mpf(1)]]
    return [[iv.mpf(q00), iv.mpf(b01 / n1)], [iv.mpf(q10), iv.mpf(b11 / n1)]]


class System:
    def __init__(self, spec):
        self.name = spec["name"]
        self.kind = spec["kind"]
        fp, fq, fs, fr, fN, fBh = [Fraction(spec[k]) for k in ("p", "q", "s", "r", "N", "Bh")]
        assert fp > 1 and fq > 0 and fs > 0 and fr > 0 and fN - 1 - fs > 0 and fBh > 0
        if self.kind == "sirs":
            assert fs < fr < fs + 1
        elif self.kind == "sir":
            assert fr == fs + 1
        elif self.kind == "closed_sirs":
            assert fr == fs
        else:
            raise ValueError(self.kind)
        self.p = frac_to_iv(spec["p"])
        self.pm1 = self.p - 1
        self.q = frac_to_iv(spec["q"])
        self.s = frac_to_iv(spec["s"])
        self.r = frac_to_iv(spec["r"])
        self.N = frac_to_iv(spec["N"])
        self.Bh = frac_to_iv(spec["Bh"])
        self.K = self.r * (1 + self.Bh) / (self.N - 1 - self.s)
        assert self.K.a > 0
        self.one = iv.mpf(1)
        self.zero = iv.mpf(0)

    def rhs(self, u, y):
        eu = iv.exp(u)
        ep = iv.exp(self.pm1 * u)
        eq = iv.exp(self.q * u)
        den = 1 + self.Bh * eq
        assert den.a > 1
        return self.K * ep * (self.N - eu - self.s * y) / den - self.r, eu - y

    def taylor(self, u0, y0, M):
        """Exact interval Taylor coefficients z^[0..M] of the solution at (u0, y0)."""
        z = self.zero
        u = [z] * (M + 1)
        y = [z] * (M + 1)
        eu = [z] * (M + 1)
        ep = [z] * (M + 1)
        eq = [z] * (M + 1)
        D = [z] * (M + 1)
        num = [z] * (M + 1)
        Q = [z] * (M + 1)
        u[0] = u0
        y[0] = y0
        eu[0] = iv.exp(u0)
        ep[0] = iv.exp(self.pm1 * u0)
        eq[0] = iv.exp(self.q * u0)
        D[0] = 1 + self.Bh * eq[0]
        assert D[0].a > 1
        num[0] = self.K * ep[0] * (self.N - eu[0] - self.s * y0)
        Q[0] = num[0] / D[0]
        for k in range(M):
            kp1 = k + 1
            u[kp1] = (Q[k] - (self.r if k == 0 else z)) / kp1
            y[kp1] = (eu[k] - y[k]) / kp1
            seu = sep = seq = z
            for j in range(kp1):
                duj = (j + 1) * u[j + 1]
                idx = k - j
                seu += duj * eu[idx]
                sep += duj * ep[idx]
                seq += duj * eq[idx]
            eu[kp1] = seu / kp1
            ep[kp1] = self.pm1 * sep / kp1
            eq[kp1] = self.q * seq / kp1
            D[kp1] = self.Bh * eq[kp1]
            snum = z
            for j in range(kp1 + 1):
                w = (self.N if j == kp1 else z) - eu[kp1 - j] - self.s * y[kp1 - j]
                snum += ep[j] * w
            num[kp1] = self.K * snum
            sq = num[kp1]
            for j in range(1, kp1 + 1):
                sq -= D[j] * Q[kp1 - j]
            Q[kp1] = sq / D[0]
        return u, y

    def taylor_with_var(self, u0, y0, M):
        """Taylor coefficients z^[0..M] AND exact variational derivatives dz^[0..M]/dz0."""
        z = self.zero
        u = [z] * (M + 1); y = [z] * (M + 1)
        eu = [z] * (M + 1); ep = [z] * (M + 1); eq = [z] * (M + 1)
        D = [z] * (M + 1); num = [z] * (M + 1); Q = [z] * (M + 1)
        # 2 variational directions: alpha=0 (d/du0), alpha=1 (d/dy0)
        du = [[z] * (M + 1) for _ in range(2)]
        dy = [[z] * (M + 1) for _ in range(2)]
        deu = [[z] * (M + 1) for _ in range(2)]
        dep = [[z] * (M + 1) for _ in range(2)]
        deq = [[z] * (M + 1) for _ in range(2)]
        dD = [[z] * (M + 1) for _ in range(2)]
        dnum = [[z] * (M + 1) for _ in range(2)]
        dQ = [[z] * (M + 1) for _ in range(2)]

        u[0] = u0; y[0] = y0
        eu[0] = iv.exp(u0); ep[0] = iv.exp(self.pm1 * u0); eq[0] = iv.exp(self.q * u0)
        D[0] = 1 + self.Bh * eq[0]
        assert D[0].a > 1
        w0 = self.N - eu[0] - self.s * y0
        num[0] = self.K * ep[0] * w0
        Q[0] = num[0] / D[0]
        for a in range(2):
            du[a][0] = self.one if a == 0 else z
            dy[a][0] = self.one if a == 1 else z
            deu[a][0] = eu[0] * du[a][0]
            dep[a][0] = self.pm1 * ep[0] * du[a][0]
            deq[a][0] = self.q * eq[0] * du[a][0]
            dD[a][0] = self.Bh * deq[a][0]
            dnum[a][0] = self.K * (dep[a][0] * w0 + ep[0] * (-deu[a][0] - self.s * dy[a][0]))
            dQ[a][0] = (dnum[a][0] - dD[a][0] * Q[0]) / D[0]

        for k in range(M):
            kp1 = k + 1
            u[kp1] = (Q[k] - (self.r if k == 0 else z)) / kp1
            y[kp1] = (eu[k] - y[k]) / kp1
            seu = sep = seq = z
            for j in range(kp1):
                duj = (j + 1) * u[j + 1]
                idx = k - j
                seu += duj * eu[idx]
                sep += duj * ep[idx]
                seq += duj * eq[idx]
            eu[kp1] = seu / kp1
            ep[kp1] = self.pm1 * sep / kp1
            eq[kp1] = self.q * seq / kp1
            D[kp1] = self.Bh * eq[kp1]
            snum = z
            for j in range(kp1 + 1):
                wj = (self.N if j == kp1 else z) - eu[kp1 - j] - self.s * y[kp1 - j]
                snum += ep[j] * wj
            num[kp1] = self.K * snum
            sq = num[kp1]
            for j in range(1, kp1 + 1):
                sq -= D[j] * Q[kp1 - j]
            Q[kp1] = sq / D[0]

            for a in range(2):
                du[a][kp1] = dQ[a][k] / kp1
                dy[a][kp1] = (deu[a][k] - dy[a][k]) / kp1
                dseu = dsep = dseq = z
                for j in range(kp1):
                    idx = k - j
                    uj1 = (j + 1) * u[j + 1]
                    duj1 = (j + 1) * du[a][j + 1]
                    dseu += duj1 * eu[idx] + uj1 * deu[a][idx]
                    dsep += duj1 * ep[idx] + uj1 * dep[a][idx]
                    dseq += duj1 * eq[idx] + uj1 * deq[a][idx]
                deu[a][kp1] = dseu / kp1
                dep[a][kp1] = self.pm1 * dsep / kp1
                deq[a][kp1] = self.q * dseq / kp1
                dD[a][kp1] = self.Bh * deq[a][kp1]
                dsnum = z
                for j in range(kp1 + 1):
                    idx = kp1 - j
                    wj = (self.N if j == kp1 else z) - eu[idx] - self.s * y[idx]
                    dwj = -deu[a][idx] - self.s * dy[a][idx]
                    dsnum += dep[a][j] * wj + ep[j] * dwj
                dnum[a][kp1] = self.K * dsnum
                dsq = dnum[a][kp1] - dD[a][0] * Q[kp1]
                for j in range(1, kp1 + 1):
                    dsq -= dD[a][j] * Q[kp1 - j] + D[j] * dQ[a][kp1 - j]
                dQ[a][kp1] = dsq / D[0]
        return u, y, du, dy

    def eval_poly(self, coeffs, h):
        res = self.zero
        for v in reversed(coeffs):
            res = res * h + v
        return res

    def rough_enclosure(self, Z0u, Z0y, h):
        """Find box Zt = (Ztu, Zty) verifying Picard-Lindelof Z0 + [0, h]*f(Zt) strict subset Zt."""
        oh = iv.mpf([0, h])
        fu, fy = self.rhs(Z0u, Z0y)
        Ztu = iv_inflate(iv_hull(Z0u, Z0u + oh * fu), iv.mpf("0.15"))
        Zty = iv_inflate(iv_hull(Z0y, Z0y + oh * fy), iv.mpf("0.15"))
        for _ in range(12):
            fu, fy = self.rhs(Ztu, Zty)
            nu = Z0u + oh * fu
            ny = Z0y + oh * fy
            if iv_subset_strict(nu, Ztu) and iv_subset_strict(ny, Zty):
                return Ztu, Zty
            Ztu = iv_inflate(iv_hull(Z0u, nu), iv.mpf("0.2"))
            Zty = iv_inflate(iv_hull(Z0y, ny), iv.mpf("0.2"))
        return None

    def eq_func(self, u):
        return self.K * iv.exp(self.pm1 * u) * (self.N - (1 + self.s) * iv.exp(u)) - self.r * (1 + self.Bh * iv.exp(self.q * u))

    def eq_deriv(self, u):
        eu = iv.exp(u)
        ep = iv.exp(self.pm1 * u)
        eq = iv.exp(self.q * u)
        return (self.K * self.pm1 * ep * (self.N - (1 + self.s) * eu)
                - self.K * (1 + self.s) * ep * eu
                - self.r * self.Bh * self.q * eq)

    def prove_unique_equilibrium(self, umin, umax):
        """Prove E1=(0,1) is the unique equilibrium with u in [umin, umax]."""
        assert umin < 0 < umax
        # Confirm g'(u) < 0 on [-delta, delta]
        delta = mp.mpf(iv.mpf("0.01").a)
        assert delta > 0
        d_iv = iv.mpf([-delta, delta])
        assert self.eq_deriv(d_iv).b < 0, f"g' not negative near 0: {self.eq_deriv(d_iv)}"
        # For any u with (1+s)*exp(u) >= N, g(u) = K*e^{(p-1)u}*(<=0) - r*(>0) < 0 trivially.
        u_cap = min(umax, mp.mpf(iv.log(self.N / (1 + self.s)).b))
        # Confirm g(u) > 0 on [umin, -delta] and g(u) < 0 on [delta, u_cap]
        for lo, hi, sign in [(umin, -delta, 1), (delta, u_cap, -1)]:
            if lo >= hi:
                continue
            stack = [(lo, hi)]
            checked = 0
            while stack:
                a, b = stack.pop()
                checked += 1
                assert checked < 5000
                val = self.eq_func(iv.mpf([a, b]))
                if sign > 0 and val.a > 0:
                    continue
                if sign < 0 and val.b < 0:
                    continue
                assert b - a > mp.mpf("1e-12"), f"Equilibrium check stalled on [{a}, {b}]: {val}"
                m = (a + b) / 2
                stack.append((a, m))
                stack.append((m, b))

    def certify_return(self, u0_str):
        """Rigorous Lohner-parallelepiped Poincare return map from (u0, 1) to Sigma={u>0, y=1}."""
        u0 = frac_to_iv(u0_str)
        assert u0.a > 0
        # Initial state: c + Q * r_box with exact point start
        c = [mid_pt(u0), self.one]
        Q = [[self.one, self.zero], [self.zero, self.one]]
        # Include any tiny rounding width of u0 in r_box[0]
        r_box = [u0 - c[0], self.zero]
        assert r_box[0].a <= 0 <= r_box[0].b and r_box[1].a <= 0 <= r_box[1].b

        def state_box(c_, Q_, rb_):
            dv = iv_mat_vec(Q_, rb_)
            return c_[0] + dv[0], c_[1] + dv[1]

        s_min = (self.N - iv.exp(u0) - self.s).a
        y_min = iv.mpf(1).a
        assert s_min > 0, f"Initial point outside biological simplex: S={s_min}"
        t = self.zero
        phase = 0  # 0: leaving Sigma (dy>0); 1: y>1 or u<0; 2: y<1
        umin = u0.a
        umax = u0.b
        M = ORDER
        steps = 0
        h_target = mp.mpf("0.06")
        while steps < 500:
            steps += 1
            assert c[0].a == c[0].b and c[1].a == c[1].b
            assert r_box[0].a <= 0 <= r_box[0].b and r_box[1].a <= 0 <= r_box[1].b
            Z0u, Z0y = state_box(c, Q, r_box)
            # Choose step size from center Taylor coefficients
            cu, cy = self.taylor(c[0], c[1], M)
            mag = max(abs(cu[M].b), abs(cu[M].a), abs(cy[M].b), abs(cy[M].a))
            if mag > 0:
                h_est = (mp.mpf("1e-36") / mag) ** (mp.mpf(1) / M) * mp.mpf("0.8")
                h = min(h_target, h_est)
            else:
                h = h_target
            assert h > 0
            # Find Picard-Lindelof rough enclosure
            re = None
            for _ in range(10):
                re = self.rough_enclosure(Z0u, Z0y, h)
                if re is not None:
                    break
                h *= mp.mpf("0.5")
            assert re is not None and h > 0, "Rough enclosure failed"
            Ztu, Zty = re
            # Verify entire rough enclosure stays strictly inside the open biological simplex
            # Omega = {I > 0, R > 0, I + R < Lambda/d} (or I + R < C for closed SIRS),
            # equivalently {exp(u) > 0, y > 0, N - exp(u) - s*y > 0}.
            s_box = self.N - iv.exp(Ztu) - self.s * Zty
            assert Zty.a > 0 and s_box.a > 0, f"Left biological simplex: y={Zty}, S={s_box}"
            y_min = min(y_min, Zty.a)
            s_min = min(s_min, s_box.a)
            umin = min(umin, Ztu.a)
            umax = max(umax, Ztu.b)
            # Remainder coefficients on Zt
            ru, ry = self.taylor(Ztu, Zty, M + 1)
            h_iv = iv.mpf(h)
            assert h_iv.a == h_iv.b
            h_pow = h_iv ** (M + 1)
            rem = [ru[M + 1] * h_pow, ry[M + 1] * h_pow]
            # Point flow at center c
            Pc = [self.eval_poly(cu, h_iv), self.eval_poly(cy, h_iv)]
            # Variational map on conv(Z0 U {c}) (guaranteed to contain both Z0 and c!)
            hu, hy = iv_hull(Z0u, c[0]), iv_hull(Z0y, c[1])
            assert hu.a <= Z0u.a and Z0u.b <= hu.b and hu.a <= c[0].a and c[0].b <= hu.b
            assert hy.a <= Z0y.a and Z0y.b <= hy.b and hy.a <= c[1].a and c[1].b <= hy.b
            _, _, du, dy = self.taylor_with_var(hu, hy, M)
            DP = [
                [self.eval_poly(du[0], h_iv), self.eval_poly(du[1], h_iv)],
                [self.eval_poly(dy[0], h_iv), self.eval_poly(dy[1], h_iv)],
            ]
            # Lohner propagation absorbing mid(rem) into point center c_next so 0 stays in r_box
            M_box = iv_mat_mul(DP, Q)
            c_next = [mid_pt(Pc[0] + rem[0]), mid_pt(Pc[1] + rem[1])]
            assert c_next[0].a == c_next[0].b and c_next[1].a == c_next[1].b
            Q_next = make_orth_mid(M_box)
            assert all(Q_next[i][j].a == Q_next[i][j].b for i in range(2) for j in range(2))
            Q_next_inv = iv_inv_2x2(Q_next)
            err = [Pc[0] + rem[0] - c_next[0], Pc[1] + rem[1] - c_next[1]]
            r_next_a = iv_mat_vec(Q_next_inv, err)
            r_next_b = iv_mat_vec(iv_mat_mul(Q_next_inv, M_box), r_box)
            r_next = [r_next_a[0] + r_next_b[0], r_next_a[1] + r_next_b[1]]
            # Recenter if rounding drift ever pushed 0 outside r_next
            if not (r_next[0].a <= 0 <= r_next[0].b and r_next[1].a <= 0 <= r_next[1].b):
                rm = [mid_pt(r_next[0]), mid_pt(r_next[1])]
                c_shift = iv_mat_vec(Q_next, rm)
                c_cand = [c_next[0] + c_shift[0], c_next[1] + c_shift[1]]
                c_next = [mid_pt(c_cand[0]), mid_pt(c_cand[1])]
                r_next = [
                    r_next[0] - rm[0] + (Q_next_inv[0][0] * (c_cand[0] - c_next[0]) + Q_next_inv[0][1] * (c_cand[1] - c_next[1])),
                    r_next[1] - rm[1] + (Q_next_inv[1][0] * (c_cand[0] - c_next[0]) + Q_next_inv[1][1] * (c_cand[1] - c_next[1])),
                ]
            assert r_next[0].a <= 0 <= r_next[0].b and r_next[1].a <= 0 <= r_next[1].b
            Znu, Zny = state_box(c_next, Q_next, r_next)

            # Winding / first-return logic
            if phase == 0:
                _, dyt = self.rhs(Ztu, Zty)
                assert dyt.a > 0, f"Step 0 did not strictly leave Sigma upward: dy={dyt}"
                assert Zny.a > 1
                phase = 1
            elif phase == 1:
                # Must stay strictly in {y > 1} U {u < 0}
                assert Zty.a > 1 or Ztu.b < 0, f"Phase 1 violated on step {steps}: Ztu={Ztu}, Zty={Zty}"
                if Zny.b < 1 and Znu.b < 0:
                    phase = 2
            elif phase == 2:
                if Zny.a > 1:
                    # Crossing step! Must have u > 0 and dy/dt > 0 across entire Zt!
                    _, dyt = self.rhs(Ztu, Zty)
                    assert Ztu.a > 0 and dyt.a > 0 and Z0y.b < 1, (
                        f"Non-transverse crossing: Ztu={Ztu}, Z0y={Z0y}, dyt={dyt}"
                    )
                    # Rigorous bisection for hs in [0, h] with y(hs) = 1
                    def eval_state(s_iv):
                        sp = s_iv ** (M + 1)
                        Pc_s = [self.eval_poly(cu, s_iv), self.eval_poly(cy, s_iv)]
                        DP_s = [
                            [self.eval_poly(du[0], s_iv), self.eval_poly(du[1], s_iv)],
                            [self.eval_poly(dy[0], s_iv), self.eval_poly(dy[1], s_iv)],
                        ]
                        dv_s = iv_mat_vec(iv_mat_mul(DP_s, Q), r_box)
                        return (Pc_s[0] + dv_s[0] + ru[M + 1] * sp,
                                Pc_s[1] + dv_s[1] + ry[M + 1] * sp)
                    slo, shi = mp.mpf(0), mp.mpf(h)
                    for _ in range(180):
                        sm = (slo + shi) / 2
                        if sm == slo or sm == shi:
                            break
                        _, ym = eval_state(iv.mpf(sm))
                        if ym.b < 1:
                            slo = sm
                        elif ym.a > 1:
                            shi = sm
                        else:
                            break
                    assert eval_state(iv.mpf(slo))[1].b < 1 and eval_state(iv.mpf(shi))[1].a > 1
                    u_ret, _ = eval_state(iv.mpf([slo, shi]))
                    assert u_ret.a > 0
                    assert (self.N - iv.exp(u_ret) - self.s).a > 0
                    return (u_ret, u_ret - u0, t + iv.mpf([slo, shi]),
                            mp.mpf(umin), mp.mpf(umax), mp.mpf(y_min), mp.mpf(s_min), steps)
                else:
                    assert Zty.b < 1 or Ztu.b < 0, f"Phase 2 premature touch of Sigma: Ztu={Ztu}, Zty={Zty}"

            c, Q, r_box = c_next, Q_next, r_next
            t += h_iv
        raise AssertionError(f"Return not reached within {steps} steps (t={t})")


def sanity_check_variational(sys0):
    """Cross-check all 4 Jacobian entries of taylor_with_var against central finite differences."""
    u0 = iv.mpf("0.5"); y0 = iv.mpf("1.1"); h = iv.mpf("0.02"); eps = iv.mpf("1e-20")
    _, _, du, dy = sys0.taylor_with_var(u0, y0, 12)
    up, yp = sys0.taylor(u0 + eps, y0, 12)
    um, ym = sys0.taylor(u0 - eps, y0, 12)
    up2, yp2 = sys0.taylor(u0, y0 + eps, 12)
    um2, ym2 = sys0.taylor(u0, y0 - eps, 12)
    checks = [
        ((sys0.eval_poly(up, h) - sys0.eval_poly(um, h)) / (2 * eps), sys0.eval_poly(du[0], h)),
        ((sys0.eval_poly(up2, h) - sys0.eval_poly(um2, h)) / (2 * eps), sys0.eval_poly(du[1], h)),
        ((sys0.eval_poly(yp, h) - sys0.eval_poly(ym, h)) / (2 * eps), sys0.eval_poly(dy[0], h)),
        ((sys0.eval_poly(yp2, h) - sys0.eval_poly(ym2, h)) / (2 * eps), sys0.eval_poly(dy[1], h)),
    ]
    for fd, an in checks:
        assert max(abs(mp.mpf(fd.a) - mp.mpf(an.b)), abs(mp.mpf(fd.b) - mp.mpf(an.a))) < mp.mpf("1e-30"), (fd, an)


def main():
    t_start = time.time()
    mp.dps = DPS
    iv.dps = DPS
    sanity_check_variational(System(WITNESSES[0]))
    print("Variational Taylor recurrence cross-checked.", file=sys.stderr)

    for spec in WITNESSES:
        t0 = time.time()
        sy = System(spec)
        print(f"\n=== {sy.name} ===", file=sys.stderr)
        # Print exact K and linearization at E1=(0,1)
        h1 = sy.N - 1 - sy.s
        kp_over_k = sy.p - sy.q * sy.Bh / (1 + sy.Bh)
        j11 = sy.r * (kp_over_k - 1) - sy.r / h1
        tr_e1 = j11 - 1
        det_e1 = -j11 + sy.r * sy.s / h1
        print(
            f"  K in [{mp.nstr(mp.mpf(sy.K.a), 12)}, {mp.nstr(mp.mpf(sy.K.b), 12)}], "
            f"tr(E1)~{mp.nstr(mp.mpf(tr_e1.a), 6)}, det(E1)~{mp.nstr(mp.mpf(det_e1.a), 8)}",
            file=sys.stderr,
        )
        results = []
        umin_all = mp.mpf("1e9")
        umax_all = mp.mpf("-1e9")
        ymin_all = mp.mpf("1e9")
        smin_all = mp.mpf("1e9")
        for idx, us in enumerate(spec["us"]):
            u0 = frac_to_iv(us)
            u_ret, du, T, umin, umax, ymin, smin, nsteps = sy.certify_return(us)
            expected_sign = 1 if idx % 2 == 0 else -1
            if expected_sign > 0:
                assert du.a > 0, f"Expected + at u={us}, got {du}"
            else:
                assert du.b < 0, f"Expected - at u={us}, got {du}"
            w = float(mp.mpf(du.b) - mp.mpf(du.a))
            print(
                f"  u={us:>4s} -> du in [{mp.nstr(mp.mpf(du.a), 10)}, {mp.nstr(mp.mpf(du.b), 10)}] "
                f"({'+' if expected_sign>0 else '-'}, width={w:.2e}, steps={nsteps}, T~{mp.nstr(mp.mpf(T.a), 8)})",
                file=sys.stderr,
            )
            results.append((u0, u_ret, du))
            umin_all = min(umin_all, umin)
            umax_all = max(umax_all, umax)
            ymin_all = min(ymin_all, ymin)
            smin_all = min(smin_all, smin)
        # Check strict pairwise disjointness of segments I_k = [min(u_k, P(u_k)), max(u_k, P(u_k))]
        for k in range(len(results) - 1):
            hi_k = max(results[k][0].b, results[k][1].b)
            lo_next = min(results[k + 1][0].a, results[k + 1][1].a)
            assert hi_k < lo_next, f"Segments {k} and {k+1} overlap!"
        # Prove E1=(0,1) is the UNIQUE equilibrium on [umin_all, umax_all]
        sy.prove_unique_equilibrium(umin_all, umax_all)
        print(
            f"  CERTIFIED: 6 distinct nested limit cycles in open Omega; unique eq on "
            f"x in [{mp.nstr(mp.exp(umin_all), 6)}, {mp.nstr(mp.exp(umax_all), 6)}], "
            f"y_min>={mp.nstr(ymin_all, 6)}, (N-x-sy)_min>={mp.nstr(smin_all, 6)} "
            f"({time.time() - t0:.1f}s)",
            file=sys.stderr,
        )

    print(f"\nALL THREE 6-LIMIT-CYCLE CERTIFICATES PASSED in {time.time() - t_start:.1f}s", file=sys.stderr)
    print(json.dumps({"global_limit_cycles_lower_bound": 6, "models_certified": len(WITNESSES)}))


if __name__ == "__main__":
    main()
```

### `certify_order5_boundaries.py`

SHA-256: `df63db2ef062afe8ba745f82622d5f234e5820d9f48b91d8ca1b90382b20bd16` (Python 3.12 + `mpmath`, assertions required).

```python
#!/usr/bin/env python3
"""
Exact Fraction / centered-form MVT Poincare-Miranda certification of codimension-5 weak foci
on the two epidemiological boundary strata (on the Hopf surface tr = 0, cubic V_1 = 0):
  - Permanent-immunity SIR: delta = 0, r = s + 1 (L = 0, lower Case (A) boundary)
  - Closed constant-population SIRS: d = 0, r = s (U_2 = 0, upper Case (A) boundary)
Uses the exact focus polynomials (g, W_1, W_2, W_3) from the Lienard reduction (PR #500).
Certifies existence, uniqueness, and nonsingular 4x4 Jacobian of (g, W_1, W_2, h_rs) with
respect to (R, B, A, z) inside an eps=1e-24 box, plus -W_3 > 0, strict positivity of
(p-1, q, s, r, g, D), and strict separation U_1 < 0 from the Case (A)/(B) boundary.
(The remaining two linear unfolding directions tr and cubic V_1 follow analytically via
d(tr)/dr = 1/m_0 > 0 and d(cubic)/dw = v/(S+v) > 0, keeping r-s = rs0 fixed.)
"""
from fractions import Fraction as Q
from math import comb, gcd, lcm
import mpmath as mp

class P(dict):
    def __init__(self, x=0):
        if isinstance(x, int):
            x = {(0,)*4: x} if x else {}
        super().__init__(x)
    def __add__(self, x):
        d = self.copy()
        for k, v in P(x).items():
            nv = d.get(k, 0) + v
            if nv: d[k] = nv
            else: d.pop(k, None)
        return P(d)
    __radd__ = __add__
    def __neg__(self): return P({k: -v for k, v in self.items()})
    def __sub__(self, x): return self + (-P(x))
    def __rsub__(self, x): return P(x) + (-self)
    def __mul__(self, x):
        if isinstance(x, (int, Q)):
            return P({k: v*x for k, v in self.items()}) if x else P(0)
        d = {}
        for (a,b,c,e), v in P(x).items():
            for (i,j,k,l), u in self.items():
                t = (a+i, b+j, c+k, e+l)
                d[t] = d.get(t, 0) + u*v
        return P({k: v for k, v in d.items() if v})
    __rmul__ = __mul__
    def __pow__(self, n):
        r = P(1)
        for _ in range(n): r = r * self
        return r

def norm(p):
    d = gcd(*p.values())
    return P({k: v//d for k, v in p.items()})

def build_polys():
    R, B0, A, X = [P({tuple(int(i==j) for j in range(4)): 1}) for i in range(4)]
    T = R + B0*X
    w = 1 + R*A + X*(1+B0)
    v = R*A*B0
    e = 1 - R
    H = [P(1), -R]; E = [P(1)]
    F = [P(0), P(0), P(1), 1 - 3*R + T]
    G = [P(0), P(0)]; B = [P(0)]
    a = w - 2*R; b = v + R*(w - R)
    for i in range(1, 11):
        E.append(E[-1]*e)
        H.append(a*H[-1] + b*H[-2])
        if i >= 3:
            F.append((e+a)*F[-1] + (b-e*a)*F[-2] - e*b*F[-3])
        B.append((R+v+R*T)*E[i-1] + T*H[i])
        G.append(sum(comb(i,j)*B[j]*H[i-j] for j in range(1,i+1)) - (R+v)*F[i+1])
    assert not any(G[:4])
    gs = []; Qs = F[:]
    for m in range(2, 6):
        Qs = [sum(comb(i,j)*Qs[i-j]*F[j] for j in range(2, i-2*m+3)) for i in range(12)]
        q2m = Qs[2*m][(0,)*4]
        G = [x*q2m for x in G]
        for i in range(2*m+1, 12):
            G[i] = G[i] - P({k: t//q2m for k, t in (G[2*m]*Qs[i]).items()})
            assert all(t % q2m == 0 for t in (G[2*m]*Qs[i]).values())
        gs.append(G[2*m+1])
    U, V = [], []
    for m, gg in enumerate(gs, 2):
        gg = norm(gg)
        U.append(P({(a-2,0,0,0): t for (a,b,c,d),t in gg.items() if not b}))
        V.append(P({(a-1,b-1,c,2*m-1-d): t for (a,b,c,d),t in gg.items() if b}))
    R, B, A, z = [P({tuple(int(i==j) for j in range(4)): 1}) for i in range(4)]
    W = [norm(U[0]*V[i] - U[i]*V[0]*z**(2*i)) for i in range(1, 4)]
    g = R*z*z*z*U[0] + B*V[0]
    # Polynomial form of m - n - rs0 = 0 (clearing positive denominator R*A*(1-A)*(R*z + B)):
    # m = (1-R)/(R*(1-A)), n = (1-A)/A + (1+A*B)*z / (A*(R*z + B))
    # => A*(1-R)*(R*z+B) - (1-A)*(R*(1-A)*(R*z+B) + R*(1+A*B)*z + rs0*R*A*(R*z+B)) = 0
    return g, W, R, B, A, z

def eval_q(f, pt):
    r, b, a, z = pt
    return sum(t * (r**i) * (b**j) * (a**k) * (z**l) for (i,j,k,l), t in f.items())

def deriv(f, idx):
    return P({k[:idx]+(k[idx]-1,)+k[idx+1:]: v*k[idx] for k, v in f.items() if k[idx]})

def centered_min_iv(f, box):
    """Certified enclosure of polynomial f on box via centered-form MVT in mpmath.iv."""
    mp.iv.dps = 60
    cs = [mp.iv.mpf(p.numerator) / mp.iv.mpf(p.denominator) for p in [((l+r)/2) for l,r in box]]
    rads = [mp.iv.mpf((r-l).numerator) / mp.iv.mpf((r-l).denominator) / 2 for l,r in box]
    biv = [mp.iv.mpf([cs[i].a - rads[i].b, cs[i].b + rads[i].b]) for i in range(4)]
    def ev(poly, xs):
        s = mp.iv.mpf(0)
        for (i,j,k,l), t in poly.items():
            ct = mp.iv.mpf(t.numerator) / mp.iv.mpf(t.denominator) if isinstance(t, Q) else mp.iv.mpf(t)
            s += ct * (xs[0]**i) * (xs[1]**j) * (xs[2]**k) * (xs[3]**l)
        return s
    val = ev(f, cs)
    for i in range(4):
        d = deriv(f, i)
        if d:
            val += ev(d, biv) * mp.iv.mpf([-rads[i].b, rads[i].b])
    return val

def certify_boundary(name, g, W, R, B, A, z, rs0, center_strs):
    mp.mp.dps = 60
    mp.iv.dps = 60
    # m - n - rs0 with positive denominator R*A*(1-A)*(R*z + B) cleared
    D_pos = R*z + B
    h_rs = A*(1-R)*D_pos - (1-A)*(R*(1-A)*D_pos + R*(1+A*B)*z + rs0*R*A*D_pos)
    system = [g, W[0], W[1], h_rs]
    c = [Q(s) for s in center_strs]
    eps = Q(1, 10**24)
    box = [(x - eps, x + eps) for x in c]
    assert all(0 < l < r < 1 for l, r in box)
    # Build Jacobian inverse at center using mpmath then round to exact Fractions
    J_mp = mp.matrix([[mp.mpf(eval_q(deriv(f, j), c).numerator) / mp.mpf(eval_q(deriv(f, j), c).denominator)
                       for j in range(4)] for f in system])
    Y_mp = J_mp ** -1
    # Convert Y to exact Fraction matrix
    Y = [[Q(int(round(Y_mp[i,j] * 10**30)), 10**30) for j in range(4)] for i in range(4)]
    # Preconditioned system F_i = sum_k Y_{ik} system_k
    pre = [sum(Y[i][k] * system[k] for k in range(4)) for i in range(4)]
    for i in range(4):
        f = pre[i]
        # Certify strict diagonal dominance of df/dx across ENTIRE box:
        # |df_i/dx_i| > sum_{j!=i} |df_i/dx_j|
        sgn = 1 if eval_q(deriv(f, i), c) > 0 else -1
        if sgn < 0: f = -f
        di = centered_min_iv(deriv(f, i), box)
        off = mp.iv.mpf(0)
        for j in range(4):
            if j != i:
                dj = centered_min_iv(deriv(f, j), box)
                off += max(abs(dj.a), abs(dj.b))
        assert di.a > off.b, f"Diag dom failed row {i}: {di.a} vs {off.b}"
        # Poincare-Miranda opposite strict signs on faces x_i = c_i +/- eps
        for side in (-1, 1):
            face = list(box)
            face[i] = (c[i] + side*eps, c[i] + side*eps)
            fv = centered_min_iv(side * f, face)
            assert fv.a > 0, f"PM failed row {i} side {side}: {fv}"
    w3 = centered_min_iv(-W[2], box)
    assert w3.a > 0
    # Verify strict separation U1 < 0 from Case (A)/(B) boundary across entire box:
    biv = [mp.iv.mpf([(mp.iv.mpf(l.numerator)/mp.iv.mpf(l.denominator)).a,
                      (mp.iv.mpf(r.numerator)/mp.iv.mpf(r.denominator)).b]) for l,r in box]
    Rv, Bv, Av, zv = biv
    ev = 1 - Rv; Sv = Rv*Av; vv = Rv*Av*Bv; Tv = Rv + Bv/zv
    wv = 1 + Rv*Av + (1+Bv)/zv
    sd = mp.iv.sqrt(wv*wv + 4*vv)
    sp = (wv + sd)/2; sm = (wv - sd)/2
    pv = 1 - (-Rv + sm)/ev; qv = (sp - sm)/ev
    up = -sm/sd; um = sp/sd
    xi = qv*up; a_p = pv - 1 - xi
    h1 = ev/Sv; mv = ev/(Rv - Sv); gv = mv/(h1*um) / (1 + up/um)
    Dv = ((Rv + (Rv+vv)/Tv)/Sv - 1)*gv - 1
    U1 = xi*(gv + 1) - a_p*Dv
    assert a_p.a > 0 and xi.a > 0 and gv.a > 0 and Dv.a > 0 and U1.b < 0
    print(f"CERTIFIED [{name}]: unique simple order-5 focus in eps=1e-24 box! "
          f"-W3 >= {mp.nstr(mp.mpf(w3.a), 6)}, U1 <= {mp.nstr(mp.mpf(U1.b), 6)}, "
          f"p in [{mp.nstr(mp.mpf(pv.a),8)}, {mp.nstr(mp.mpf(pv.b),8)}], "
          f"q in [{mp.nstr(mp.mpf(qv.a),8)}, {mp.nstr(mp.mpf(qv.b),8)}], "
          f"det(J) nonzero (diagonal dominance).")

def main():
    g, W, R, B, A, z = build_polys()
    certify_boundary("Permanent-immunity SIR (delta=0, r=s+1, L=0)", g, W, R, B, A, z, 1,
                     ["0.026555633922411961763706896569393619",
                      "0.0063488424111141387322652810679298015",
                      "0.41353330643382802068247361211608834",
                      "0.46022009591955562583777026983375749"])
    certify_boundary("Closed SIRS (d=0, r=s, U2=0)", g, W, R, B, A, z, 0,
                     ["0.026568070635764076896344422121678136",
                      "0.0063523850991317513256440364977318696",
                      "0.40965914752071941088733862170339921",
                      "0.4602310451172572792768641780916609"])

if __name__ == "__main__":
    main()
```
