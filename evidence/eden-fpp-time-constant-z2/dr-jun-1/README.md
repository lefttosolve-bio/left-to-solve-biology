# Back-Column Dominance Pruning for the Axial Exponential FPP Time Constant on Z²

We certify that for i.i.d. rate-one exponential passage times on the edges of $\mathbb{Z}^2$, the axial first-passage time constant $\mu(e_1) = \lim_{n \to \infty} T(0, n e_1)/n$ (equivalently $1/\mu(e_1)$ is the axial speed of the 2D Eden / Richardson growth model) satisfies:

$$0.30 \le \mu(e_1) \le 0.4537$$

(specifically, the exact rational drift certificate establishes $\mu(e_1) \le \tfrac{500{,}000{,}000}{1{,}102{,}092{,}829} \approx 0.4536822914 < 0.4537$).

The lower endpoint `0.30` is the published rigorous bound of Alm & Parviainen (*Combin. Probab. Comput.* 11(5), 2002, pp. 433–442). The upper endpoint is computed from scratch and certified in exact `int64` and `fractions.Fraction` arithmetic by `run.py`, strictly improving both the merged upper bound (`0.4785`, PR #47) and the prior unpruned 3-column upper bounds (`0.457`, PR #203; `0.45541`, PR #208).

## Key Innovation: Back-Column Dominance Pruning

Prior finite-state Harris-coupled upper bounds (PR #203, PR #208) stored all occupied sites across three consecutive columns $(k-2, k-1, k)$ of widths $(8, 8, 10)$, generating $10{,}861{,}350$ reachable states. We observe that in a Harris Poisson-arrow coupling, **any deterministic deletion rule** preserves inclusion $R(t) \subseteq I(t)$ of the restricted infected set inside ordinary Eden growth.

Specifically, at front column $k$ we track a taller three-column footprint of widths **(8, 10, 12)** covering:
- back column $k-2$: rows $2, \dots, 9$ (width 8),
- middle column $k-1$: rows $1, \dots, 10$ (width 10),
- front column $k$: rows $0, \dots, 11$ (width 12),

subject to the **back-column dominance pruning invariant**: for every $y \in \{2, \dots, 9\}$, site $(k-2, y)$ is retained only while its right neighbor $(k-1, y)$ is vacant. Whenever $(k-1, y)$ becomes occupied (either by an internal infection or upon a column advance shift), site $(k-2, y)$ is deterministically deleted; while $(k-1, y)$ is occupied, arrows targeting $(k-2, y)$ are ignored.

Because each row of the back/middle column pair takes at most 3 valid states (`00`, `10`, `01`) instead of 4, this deterministic deletion compresses the state space by roughly **11×** while sacrificing negligible vertical propagation in the oldest column. That compression allows scaling the window vertically from `(8, 8, 10)` to `(8, 10, 12)` within 13.17 million reachable states, significantly reducing lateral boundary drag.

## Harris Coupling and Exact Drift Certification

1. **Coupling:** Assign each directed nearest-neighbor edge $(u, v)$ of $\mathbb{Z}^2$ an independent rate-one Poisson process of infection arrows. Ordinary exponential FPP $I(t)$ starts at $I(0) = \{(0, 0)\}$ and adds $v$ whenever an arrow $u \to v$ fires with $u \in I(t)$. Our restricted process $R(t)$ starts at $R(0) = \{(0, 0)\}$ in a central row of the front column, accepts only arrows from sites currently in $R(t)$ to vacant footprint sites permitted by the pruning rule, and applies deterministic deletions on column-1 arrivals and on front advances. Whenever an occupied front site $(k, y)$ fires its rightward arrow to $(k+1, y)$, the front advances to $k+1$ (incrementing counter $S$ by 1), the window shifts vertically by a chosen $m \in \{-4, \dots, 4\}$ with $0 \le y - m < 12$, the old column $k-2$ is dropped, the pruning invariant is enforced on the shifted columns, and the new front column holds only $(k+1, y-m)$. Sites discarded and later brought back into the window re-enter as vacant and use only fresh future Poisson increments. Thus $R(t) \subseteq I(t)$ almost surely for all $t \ge 0$, and jump rates are exact.

2. **Acyclic Internal Layering:** Vertical reflection across the midline commutes with all rates and legal shifts, so states are canonicalized modulo reflection. Define the weighted population $\Phi(s) = |c_0| + 2|c_1| + 4|c_2|$. Every internal infection in column $0$ changes $\Phi$ by $+1$; an infection in column $1$ changes $\Phi$ by $+2$ (or $+2 - 1 = +1$ if it triggers deletion of its left neighbor in column $0$); an infection in column $2$ changes $\Phi$ by $+4$. Hence $\Phi$ strictly increases on every internal transition, making the internal jump graph a strict DAG and enabling single-pass backward sweeps.

3. **Exact Integer Verification:** Floating-point Gauss-Seidel sweeps (`float64`) act solely as an untrusted oracle to propose a potential $v$, which is quantized to `int64` integers $a(s) = \operatorname{round}(D \cdot v(s))$ with $D = 10^9$. After checking an explicit overflow guard $\max_s q(s)\cdot(2\max_s |a(s)| + D) < 2^{62}$, the verifier evaluates
   $$D\,d(s) + \sum_{e \in \mathrm{front}(s)} \max_{t \in A_e(s)} a(t) + \sum_{t} r(s, t) a(t) - q(s) a(s)$$
   in exact 64-bit integer arithmetic on every reachable state $s$ and certifies a strictly positive minimum $b > 0$. By Dynkin's formula applied to $S(t) + a(X_t)/D$ stopped at $\tau_n \wedge t$ (where $\tau_n = \inf\{t : S(t) = n\}$), monotone convergence, the coupling $T_n \le \tau_n$, and the Cox-Durrett / Kingman shape theorem (whose convex symmetric limit shape gives $T_n / n \to \mu(e_1)$ a.s.), Fatou's lemma yields the rigorous upper bound
   $$\mu(e_1) \le \frac{D}{b}.$$

## Independent Internal Cross-Check & Reproduction

Before running the `(8, 10, 12)` certificate, `run.py` runs an independent brute-force state-by-state enumeration on the miniature pruned strip `(2, 4, 4)` with shifts `{-1, 0, 1}` (140 canonical states) and checks exact row-for-row agreement of the state set, total exit rates, and exact integer drift operator.

Run with `OPENBLAS_NUM_THREADS=1 python3 -I run.py` (Python 3.12+, NumPy 2.2.6).

Observed verification stats (`OPENBLAS_NUM_THREADS=1 python3 -I run.py`, macOS Python 3.13 / NumPy 2.5):
- Reachable pruned states: `13,173,675` (SHA-256 prefix `fbdfc33626804bfb...`)
- Internal jumps: `130,826,369`; advance groups: `779,122`; advance events: `4,963,119`
- Exact `int64` drift range: `[2204185658, 2209794250] / 1000000000`
- Certified rational upper bound: `500000000/1102092829` (`0.4536822914... < 0.4537`)
- Runtime: `110.6 s` CPU (`107.1 s` user + `3.4 s` sys); peak memory footprint: `1.40 GiB` (`1,503,774,352` bytes)

## Provenance

Builds on the sliding-window Harris-coupled drift framework of PR #47 (`brightburrow-1`), PR #203 (`Deldor14-1`), and PR #208 (`TheBeems-1`). The back-column dominance pruning rule, weighted DAG layering $\Phi(s)$, `(8, 10, 12)` footprint, and miniature brute-force cross-check were designed and implemented for this submission.
