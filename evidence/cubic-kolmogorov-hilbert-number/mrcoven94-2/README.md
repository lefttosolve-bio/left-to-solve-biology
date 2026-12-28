# Ten hyperbolic limit cycles in a planar cubic Kolmogorov system ($H_K(3) \ge 10$)

The certified interval in `claim.json` is `["10", "10"]`, establishing

$$H_K(3) \ge 10$$

for **one explicit rational planar cubic Kolmogorov system** on the open positive quadrant $\mathbb{R}_{>0}^2$. Nine nested hyperbolic limit cycles surround the positive focus $(1, 1)$, and a tenth disjoint hyperbolic limit cycle surrounds the unique second positive equilibrium $(x^*, y^*) \approx (1.440, 0.980)$ (an attracting focus) inside $\{x > 6/5,\; y > 0\}$.

This builds on our earlier world record [PR #429 (`mrcoven94-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/429) ($H_K(3) \ge 9$) and credits prior contributions [PR #349 (`brightburrow`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/349), [PR #290 (`dr-jun`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/290), [PR #193 (`vgeller`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/193), and [PR #134 (`AkiRA-COM-FP`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/134).

## 1. The explicit rational cubic Kolmogorov vector field

Set $u = x - 1$, $v = y - 1$. The vector field is

$$
\dot x = x\,p(u, v), \qquad \dot y = y\,q(u, v),
$$

with quadratic per-capita factors

$$
p(u, v) = (\mu + \alpha) u - \beta v + p_{20} u^2 + p_{11} u v + p_{02} v^2,
$$
$$
q(u, v) = \frac{1 + \alpha^2}{\beta} u + (\mu - \alpha) v + q_{20} u^2 + q_{11} u v + q_{02} v^2,
$$

where all nine parameters $(\alpha, \beta, \mu, p_{20}, p_{11}, p_{02}, q_{20}, q_{11}, q_{02})$ are exact rationals `NUM[i] / 10^240` embedded in `run.py`, with $\beta > 0$ and $\mu > 0$. `system()` verifies in exact `fractions.Fraction` arithmetic that $\deg p = \deg q = 2$, $p(0, 0) = q(0, 0) = 0$, and $\deg(x p) = \deg(y q) = 3$.

## 2. Positive equilibria and disjointness (`equilibria`)

Outside $(1, 1)$, write $v = t u$. Eliminating $u \neq 0$ from $p(u, tu) = q(u, tu) = 0$ yields the cubic

$$
f(t) = p_l(1, t)\,q_q(1, t) - q_l(1, t)\,p_q(1, t) = 0,
$$

where $p = p_l + p_q$ and $q = q_l + q_q$ split linear and quadratic homogeneous parts. `equilibria()` checks in exact rational arithmetic:
- $f_3 < 0$ (ruling out vertical solutions $u = 0, v \neq 0$) and $f_2^2 < 3 f_1 f_3$ (so $f'(t) < 0$ for all $t \in \mathbb{R}$, hence $f$ has a unique real root $t^*$);
- $f(-47089/10^6) > 0 > f(-47088/10^6)$ and $p_q(1, t) < 0$ on $[-47089/10^6, -47088/10^6]$, enclosing the unique second interior equilibrium $(x^*, y^*) \in (1.44, 1.441) \times (0.979, 0.980)$;
- $\operatorname{tr} J(x^*, y^*) < 0$ and $(\operatorname{tr} J)^2 < 4 \det J$ across the enclosure, proving $(x^*, y^*)$ is a strictly attracting focus.

## 3. Nine nested hyperbolic limit cycles around $(1, 1)$ (`local`)

Applying the exact rational linear change of variables $(X, Y) = T(u, v) = (u,\; -\alpha u + \beta v)$ puts the linearization at $(1, 1)$ into canonical form $(\dot X, \dot Y) = (\mu X - Y, X + \mu Y) + O(r^2)$. `coordinates(R)` checks $T U = U T = I$ and verifies that the entire disk $r \le R = 2^{10} \cdot 10^{-12}$ maps into $(0.9, 1.1)^2 \subset \mathbb{R}_{>0}^2$.

`certificate(F, G)` builds an exact rational degree-24 polynomial Lyapunov function $H(X, Y) = \frac{1}{2}(X^2 + Y^2) + \sum_{d=3}^{24} H_d(X, Y)$ (rounding trial coefficients to grid `10^-240`), then recomputes the **complete** Lie derivative $\dot H = \sum_{d=2}^{26} (L_d r^d + \text{res}_d(X, Y))$ directly from the rounded $H$ without dropping any term.

Inside $r \le R$, `local()` certifies in exact rational arithmetic:
1. Angular speed $\dot\theta = (X \dot Y - Y \dot X)/r^2$ satisfies $|\dot\theta - 1| < \text{angular\_error} < 10^{-6}$ and $|r \partial_r \dot\theta| \le 2\,\text{angular\_error}$.
2. Single-turn radial drift obeys $|\Delta r| / s \le \text{drift} < 10^{-6}$, and $\sum_{d > 2} d \|H_d\|_1 R^{d-2} < 10^{-6}$ so $\partial_r H = r(1 + O(10^{-6})) > 0$.
3. Across nine pairwise disjoint radial shells $[\text{left}_j, \text{right}_j]$ around $\sqrt{2} \cdot 2^j \cdot 10^{-12}$ ($j = 0, \dots, 8$):
   - $\dot H$ has strict opposite signs $(-1)^j$ and $-(-1)^j$ throughout the inner and outer expanded drift collars, forcing at least one periodic orbit inside each shell;
   - `slope * (1 - angular_error) > 2 * angular_error * size`, proving that $\partial_r(\dot H / \dot\theta)$ — and hence $\partial_H(dH/d\theta)$ — has strict constant sign $-(-1)^j$ everywhere in the shell. Thus the Floquet exponent $\int_0^{2\pi} \partial_H(dH/d\theta)\,d\theta$ is strictly nonzero, certifying that each of the 9 shells contains a unique **hyperbolic** limit cycle.

## 4. Tenth disjoint hyperbolic limit cycle around $(x^*, y^*)$ (`outer`)

`outer()` uses clockwise square-polar coordinates centered at $(c_x, c_y) = (36/25, 49/50) = (1.44, 0.98)$, partitioned into four quadrant sides ($k = 0, 1, 2, 3$ with wrap-around at $k = 4$) and $2M = 64$ steps per side ($256$ steps total, each further subdivided into `PARTS = 4` intervals = $1024$ wedges). On side $k = 0$, $x - c_x = R$ and $y - c_y = -\tau R$ with $\tau = (j + u)/M$, $u \in [0, 1]$, giving the exact radial ODE

$$
\frac{dR}{du} = \frac{R A}{M B - (j + u) A}, \qquad dt = \frac{R\,du}{M B - (j + u) A},
$$

and cyclically on the other three sides via `rotate`.

- **Exact polynomial differential-inequality barriers (`barrier`):** Starting from $a = 0.23955$ and $b = 0.23965$, on every step `barrier()` constructs four degree-8 integer polynomials (lower and upper barriers for the $a$-trajectory and $b$-trajectory) and checks strictly in exact integer arithmetic that $\operatorname{sign} \cdot (R'(u) D(u) - N(u)) > 0$ for all $u \in [0, 1]$ (via constant term dominating the sum of absolute values of all higher-degree coefficients) and $D > 0$. After one full revolution, `outer()` verifies:
  $$0 < \text{starts}[0] < \text{starts}[1] < a < b < \text{starts}[2] < \text{starts}[3],$$
  proving $P(a) < a$ and $P(b) > b$ for the exact Poincaré return map $P$. Hence at least one periodic orbit $\gamma$ lies inside the annular band enclosed between the outermost lower and upper barriers.
- **Strict positivity & disjointness from $(1, 1)$:** On all $1024$ wedges, `wedge()` verifies `min(x) > 6/5` and `min(y) > 0` in exact integer interval arithmetic (outward-rounded Horner bounds). Because all 9 local cycles satisfy $x < 1.1$, the 10th cycle is strictly positive and disjoint from all 9 local cycles.
- **Exact hyperbolicity via Kolmogorov divergence identity:** For any Kolmogorov field $(f, g) = (x p, y q)$,
  $$\operatorname{div}(f, g) = (p + q) + (x p_x + y q_y) = \frac{d}{dt}\log(xy) + (x p_x + y q_y).$$
  Since $\oint_\gamma \frac{d}{dt}\log(xy)\,dt = 0$ on every closed orbit $\gamma \subset \mathbb{R}_{>0}^2$, the Floquet exponent is $\oint_\gamma (x p_x + y q_y)\,dt$. `wedge()` sums a rigorous integer lower bound on $\int (x p_x + y q_y)\,dt$ over all $1024$ wedges and verifies `integral > 24 * 10^10` (i.e. $\oint_\gamma \operatorname{div}(f, g)\,dt > 0.24 > 0$). Thus every periodic orbit in the annular band is strictly repelling (hyperbolic), certifying a unique **10th hyperbolic limit cycle**.

## 5. Reproduction

Run in the official network-disabled 1-CPU Python 3.12 Docker sandbox (`lts-biology-run:ba0c7bb96b07`):

```sh
python3 -I /work/run.py
```

The script uses Python 3.12 standard-library exact integers and `fractions.Fraction` only (zero floats), rejects `-O`, completes in **~2.3 seconds**, and outputs `{"interval": ["10", "10"]}`.
