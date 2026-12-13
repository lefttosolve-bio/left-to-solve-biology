# Sharp Weighted Recovery Storage & Kinetic Certificates for SAIRS Global Stability

This is an exact-arithmetic certified region for [Ottaviano, Sensi, and Sottile (2022), Conjecture 15](https://arxiv.org/abs/2109.05122) on the SAIRS epidemic model with vaccination and asymptomatic spreaders. The claimed quantity is the exact eight-dimensional volume of **7 pairwise-disjoint closed rational parameter boxes** in the original rate coordinates $(\mu, \nu, \gamma, \alpha, \delta_A, \delta_I, \beta_A, \beta_I)$, all lying strictly inside the open-conjecture regime $\beta_A > \delta_I$, $R_0 > 1$, and $a < h$ (i.e., strictly outside the known $\beta_A < \delta_I$ theorem and strictly outside the $a \ge h$ branch of PR #389). The general conjecture remains open.

## Summary of Certified Progress

1. **Exact 8D volume:**
   $$\frac{1794456780798124324979221598820570872461145702695776347469481374999996063}{3906250000000000000000000000000000000000000000000000000000} \approx 4.5938 \times 10^{14},$$
   more than $26{,}000\times$ larger than PR #442 ($\approx 1.765 \times 10^{10}$), using the same $\delta_I \in [1/10, 3]$ time-scale range.
2. **Scale-invariant dimensionless $\log_2(\text{rate}/\delta_I)$ volume:** On the $\delta_I = 1$ slice of `Core_Kinetic` alone, the certified box contains an integer $\log_2$-ratio hyperrectangle with side lengths $(43, 43, 5, 37, 37, 7, 54)$ and projected volume **$4{,}784{,}121{,}090$** ($4.64\times$ larger than PR #442's $1{,}031{,}237{,}568$).
3. **Genuinely new rate-ratio regime outside all three tests of PR #442:** Theorem B introduces a sharper compartment-entropy dissipation bound together with a frequency-weighted $L_2$-gain recovery storage function $\gamma_0^2 s^2 - r^2 - Q' \ge 0$. Three Theorem B boxes (`Uncovered_PR442`, `LowR0_SlowDemo`, `ModGamma_Weighted`) are verified in exact `Fraction` arithmetic to **fail PR #389 ($a < h$) and fail all three sufficient tests of PR #442** (kinetic $mC < D$, single recovery square, and two-variable recovery $50 c^2 \sqrt{S_*} > 13$). In particular, `Uncovered_PR442` strictly contains the explicit uncovered parameter point highlighted at the end of PR #442: $(\mu, \nu, \gamma, \alpha, \delta_A, \delta_I, \beta_A, \beta_I) = (10^{-6}, 10^{-6}, 1/100, 1, 1/1000, 1, 2, 8)$.

## Parameter Boxes

Write $z = 10^{-12}$. Every box has strictly positive endpoints, satisfies $\beta_A > \delta_I$, $R_0 > 1$, $a < h$, and is pairwise interior-disjoint from every other box.

| Box | Method | $\mu$ | $\nu$ | $\gamma$ | $\alpha$ | $\delta_A$ | $\delta_I$ | $\beta_A$ | $\beta_I$ |
|---|---|---|---|---|---|---|---|---|---|
| `Core_Kinetic` | Thm A | $[z, 20]$ | $[z, 20]$ | $[2, 64]$ | $[z, 1/4]$ | $[z, 1/4]$ | $[1/2, 1]$ | $[256, 32768]$ | $[z, 32768]$ |
| `HighTurnover_Kinetic` | Thm A | $[20, 40]$ | $[z, 20]$ | $[2, 64]$ | $[z, 1/4]$ | $[z, 1/4]$ | $[1/2, 1]$ | $[512, 32768]$ | $[z, 32768]$ |
| `Fast_Kinetic` | Thm A | $[z, 2]$ | $[z, 2]$ | $[64, 128]$ | $[60, 120]$ | $[z, 50]$ | $[1/10, 3]$ | $[512, 4096]$ | $[8192, 65536]$ |
| `Uncovered_PR442` | Thm B ($\gamma_0^2=1$) | $[z, 10^{-5}]$ | $[z, 10^{-5}]$ | $[1/200, 1/50]$ | $[9/10, 11/10]$ | $[z, 1/100]$ | $[9/10, 11/10]$ | $[19/10, 5/2]$ | $[7, 12]$ |
| `LowR0_SlowDemo` | Thm B ($\gamma_0^2=1$) | $[z, 10^{-5}]$ | $[z, 10^{-5}]$ | $[1/200, 1/50]$ | $[9/10, 11/10]$ | $[z, 1/100]$ | $[9/10, 11/10]$ | $[17/10, 19/10]$ | $[6, 7]$ |
| `ModGamma_Weighted` | Thm B ($\gamma_0^2=4/5$) | $[z, 10^{-4}]$ | $[z, 10^{-4}]$ | $[1/10, 3/20]$ | $[9/10, 11/10]$ | $[z, 1/50]$ | $[9/10, 11/10]$ | $[2, 3]$ | $[10, 16]$ |
| `UltraSlow_SmallDA` | Thm B ($\gamma_0^2=1$) | $[z, 10^{-8}]$ | $[z, 10^{-9}]$ | $[10^{-8}, 10^{-7}]$ | $[1/2, 2]$ | $[z, 1/10]$ | $[9/10, 6/5]$ | $[5/2, 8]$ | $[16, 65536]$ |

## Model, Domain, and Endemic Equilibrium

Write $p = \beta_A$, $q = \beta_I$, $g = \gamma$, $\theta = q/p$, $a = \alpha + \delta_A + \mu$, $b = \delta_I + \mu$, $m = \mu + \nu + g$, $h = b + \alpha\theta$, and $\lambda = pA + qI$. On the invariant simplex $\Delta = \{S, A, I, R \ge 0,\; S+A+I+R = 1\}$:
$$S' = \mu + gR - (\mu + \nu + \lambda)S,\quad A' = \lambda S - aA,\quad I' = \alpha A - bI,\quad R' = \delta_A A + \delta_I I + \nu S - (\mu+g)R.$$
For any initial state with $A+I > 0$, positivity of the four rates forces $S(t), A(t), I(t), R(t) > 0$ for all $t > 0$. Setting $S_0 = (\mu+g)/m$, the unique endemic equilibrium $x^* = (S_*, A_*, I_*, R_*)$ for $R_0 = S_0 / S_* > 1$ is
$$S_* = \frac{ab}{pb + q\alpha},\quad A_* = \frac{(\mu+g)(1 - S_*) - \nu S_*}{a + g(1 + \alpha/b)},\quad I_* = \frac{\alpha A_*}{b},\quad R_* = 1 - S_* - A_* - I_*.$$
All four divisors ($b$, $pb + q\alpha$, $a + g(1+\alpha/b)$, and $\mu+g$) are verified strictly positive uniformly on every box. Write deviations $s = S - S_*$, $y = A - A_*$, $z = I - I_*$, $r = R - R_*$.

## Theorem A: Kinetic-Energy Certificate ($a < h$, $mC > D$)

Following PR #442, let $C = a + b + g$, $D = b(a+g) + \alpha g$, $j = C - m$, $\ell = D - mj$, $B = 2m^2 - \ell$, $\kappa = qS_*/b$, $l = b + \alpha\kappa$, $v = I' = \alpha y - bz$, $U = -\alpha s - v$, $F = U - Dz/m$, and $P = m/B$. When $a < h$ and $mC > D$ (so $B > m^2$), the Lyapunov function
$$V = \frac{v^2}{2\lambda} + \frac{D}{2m} z^2 + \frac{P}{2} F^2 + \epsilon U v$$
with sufficiently small $\epsilon > 0$ satisfies $\lambda' + b\lambda = pS\lambda + p(h-a)A \ge 0$ and
$$-(V - \epsilon Uv)' = \frac{B - m^2}{B} v^2 + \frac{m^2}{B}(F+v)^2 + \left(l + \frac{\lambda'}{2\lambda}\right)\frac{v^2}{\lambda},$$
while $2(Uv)' \le -\lambda U^2 + m(F+v)^2 + \left(2C + m + (\lambda+l)^2/\lambda\right)v^2$ with explicit sum-of-squares slack verified symbolically in `run.py`. Thus $V$ is positive definite in $(F, z, v)$ and strictly decreasing along infected trajectories, yielding global asymptotic stability of $x^*$ relative to $A+I > 0$.

## Theorem B: Sharp Weighted Two-Variable Recovery Storage

Let $H(T) = T - T_* - T_* \ln(T/T_*)$, $U_* = \mu + gR_*$, $c = g/U_*$, $e = q I_* S_*/U_* \in (0, 1)$, $x = S/S_*$, $t = (I/I_*)/(A/A_*)$, and $w = 1 + cr = (\mu + gR)/U_* > 0$. Differentiating $V_0 = H(S) + H(A) + \kappa H(I)$ gives
$$\frac{V_0'}{U_*} = f(w) = -D_0 + cr\left(1 - \frac{1}{x}\right), \qquad D_0 = (1-e)\frac{(x-1)^2}{x} + e\left(\frac{1}{x} + xt + \frac{1}{t} - 3\right).$$

### 1. Sharp State-Space Dissipation Bound
Fix rational parameters $\rho \ge 1$ and $d \in (0, 1)$.
- **Region $x \in [1, 1/S_*]$:** By Young's inequality $cr(1 - 1/x) \le \rho c^2 r^2 + \frac{1}{4\rho}(1 - 1/x)^2$ and $xt + 1/t \ge 2\sqrt{x}$, writing $u = \sqrt{x} \in [1, 1/\sqrt{S_*}]$ gives
  $$\frac{D_0 - \frac{1}{4\rho}(1 - 1/x)^2}{s^2} \ge G(u) := \frac{1}{S_*^2}\left[(1-e)\left(\frac{1}{u^2} - \frac{1}{4\rho u^4}\right) + e\left(\frac{2u+1}{u^2(u+1)^2} - \frac{1}{4\rho u^4}\right)\right].$$
  In `run.py`, exact polynomial differentiation verifies that for every $\rho \ge 1$ and $u = 1 + \tau \ge 1$, both $-\operatorname{numer}(f_1'(u)) = 2\rho u^2 - 1 > 0$ and
  $$-\operatorname{numer}(f_2'(u)) \propto 6\rho\tau^4 + (30\rho - 1)\tau^3 + (56\rho - 6)\tau^2 + (46\rho - 12)\tau + (14\rho - 8) > 0.$$
  Hence $G(u)$ is strictly decreasing on $[1, \infty)$, and its exact minimum over $x \in [1, 1/S_*]$ occurs at $u = 1/\sqrt{S_*}$, where the $S_*^2$ factors cancel:
  $$G(1/\sqrt{S_*}) = \frac{1 - e}{S_*} + \frac{e(2 + \sqrt{S_*})}{\sqrt{S_*}(1 + \sqrt{S_*})^2} - \frac{1}{4\rho}.$$
  This retains the $(1-e)/S_*$ term and improves the $e$-term by more than $2\times$ over the crude $\frac{3}{4\sqrt{S_*}}$ estimate.
- **Region $x \in (0, 1)$:** By AM-GM, $1 + w - 2\sqrt{w} \le (1-w)^2$ and $2 + w - 3w^{1/3} \le 2(1-w)^2$ (both slacks verified as exact polynomial identities in `run.py`), so $f(w) \le (1+e)(w-1)^2$ for all $w \ge 0$. Also $D_0(x) \ge (1 - e/4)s^2/S_*^2$ on $x \in (0, 1)$. For $r \ge 0$, $cr(1-1/x) \le 0$ so $f(w) \le -D_0$. For $r < 0$ and $w \ge d$, affinity gives $f(w) \le -d D_0 + \frac{1+e}{1-d} c^2 r^2$; for $0 < w < d$, $c^2 r^2 > (1-d)^2$ and $s^2 < S_*^2$ give $f(w) + \kappa_s s^2 \le \left(1 + e + \frac{\kappa_s S_*^2}{(1-d)^2}\right) c^2 r^2$.

Therefore, whenever $\rho \ge (1+e)/(1-d)$ and $0 < \kappa_s \le \min\!\left(G(1/\sqrt{S_*}),\; \frac{d(1-e/4)}{S_*^2},\; \frac{(\rho - 1 - e)(1-d)^2}{S_*^2}\right)$, we have $f(w) \le \rho c^2 r^2 - \kappa_s s^2$ uniformly on the entire positive simplex.

### 2. Frequency-Weighted $L_2$-Gain Recovery Storage $Q$
Set $u = \delta_A - \nu$, $d_0 = m + u$, $k = \alpha + b$, $f_1 = \delta_I - \delta_A$, $C = d_0 + k$, $D = d_0 k + \alpha f_1$, $V_1 = uk + \alpha f_1$ (note $D - V_1 = mk > 0$). With $Y = z/\alpha$, $X = r - uY$, and $E = V_1 - um$, the exact linear recovery subsystem is $r' = -d_0 r + \alpha f_1 Y - us$, $Y' = -r - kY - s$, $X' = -mX + EY$. Fix a rational gain squared $\gamma_0^2 > 0$.
- **Branch $E \ne 0$:** With $w_1 = -X/E$, $r = -u w_1' - V_1 w_1$, $s = w_1'' + C w_1' + D w_1$, define
  $$Q = \gamma_0^2 C (w_1')^2 + 2\gamma_0^2 D w_1 w_1' + (\gamma_0^2 C D - u V_1) w_1^2.$$
  Exact polynomial differentiation verifies
  $$\gamma_0^2 s^2 - r^2 - Q' = \gamma_0^2 (w_1'')^2 + \bigl(\gamma_0^2(C^2 - 2D) - u^2\bigr)(w_1')^2 + \bigl(\gamma_0^2 D^2 - V_1^2\bigr) w_1^2.$$
  $Q$ is strictly positive definite in $(w_1, w_1')$ whenever $C > 0$ and $\gamma_0^2 D(C^2 - D) - C u V_1 > 0$ (which holds identically for $\gamma_0^2 = 1$ whenever $m + 2u \ge 0$ and $V_1 \ge 0$).
- **Branch $E = 0$:** Here $V_1 = um$, $L = u+k = D/m > 0$, $T = \gamma_0^2 L^2 - u^2 = (\gamma_0^2 D^2 - V_1^2)/m^2 > 0$, $K_1 = \gamma_0^2 L - u$, and $P = (2T + K_1^2)/(2mT) > 0$. Setting $Q = P X^2 + \gamma_0^2 L Y^2$ gives the exact identity
  $$\gamma_0^2 s^2 - r^2 - Q' = \gamma_0^2 (s + LY)^2 + \frac{(TY + K_1 X)^2}{T} + X^2.$$

Taking $V = V_0/U_* + \rho c^2 Q$ yields $-V' \ge (\kappa_s - \rho c^2 \gamma_0^2) s^2 + \rho c^2(\gamma_0^2 s^2 - r^2 - Q')$. Whenever $\kappa_s > \rho c^2 \gamma_0^2$, $-V' > 0$ everywhere away from $x^*$, proving global asymptotic stability of $x^*$ relative to $A+I > 0$.

## Verification & Error Analysis

`run.py` runs in pure Python 3.12 standard library (`fractions`, `json`, `math`) in ~0.05 seconds with zero floating-point operations in any proof or bound step:
- All polynomial identities for Theorems A and B are verified coefficient-by-coefficient in sparse exact rational polynomials over $\mathbb{Q}$.
- $S_*$ is strictly increasing in $\mu$ and separately fractional-linear in $(\alpha, \delta_A, \delta_I, \beta_A, \beta_I)$ with positive denominator, so its exact box extrema are computed at the 64 corners.
- Upper square roots $s_{\text{hi}} \ge \sqrt{S_{\max}}$ are computed as dyadic rationals verified by exact squaring $s_{\text{hi}}^2 \ge S_{\max}$.
- Dependency-free rational bounds verify $\gamma_0^2 D^2 > V_1^2$ via $D = V_1 + mk$, $mC > D$ via multilinearity at $(\mu_{\min}, \nu_{\min}, \gamma_{\min})$, pairwise disjointness across all 7 boxes, strict containment of PR #442's uncovered point in `Uncovered_PR442`, and simultaneous failure of all three PR #442 tests on `Uncovered_PR442`, `LowR0_SlowDemo`, and `ModGamma_Weighted`.

## Attribution

Builds on [#442 (`mrcoven94-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/442) (kinetic energy on $a < h$ and unweighted two-variable recovery storage), [#389 (`dhirabhishek-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/389), [#218 (`Sy-Zhang-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/218), [#201 (`LostBee-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/201), [#200](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/200), and [#33](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/33).
