# Sharper uniform perturbation bounds for five hyperbolic limit cycles in the Leslie–Holling III predator–prey model

**Result.** For every parameter tuple in the closed box below, the model has at least five distinct periodic orbits in the open positive quadrant. Two attract and three repel. The certificate allows all seven parameters to vary independently by a relative radius of $2.2\times10^{-19}$.

[0thomas, #403](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/403) found the nominal example and supplied the section centers and Taylor integrator. [TheBeems, #404](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/873fc3a6f798bf4c2697b8d440e442d67f510441/evidence/leslie-holling-iii-limit-cycles/TheBeems-1) established the uniform enclosure method at radius $10^{-19}$. This checker adapts that implementation. We count the factors in each coefficient separately and cancel a shared derivative before bounding transverse motion. The certified radius increases by a factor of 2.2 in each coordinate. The cycle count stays the same.

**Mathematical background.** Yanfei Dai, Yulin Zhao and Bo Sang showed that four limit cycles can occur around a unique positive equilibrium in [*Four limit cycles in a predator-prey system of Leslie type with generalized Holling type III functional response*](https://arxiv.org/abs/1806.04401) (2018). The five-cycle construction studied here uses a different equilibrium configuration. At the nominal parameters, the three positive equilibria have abscissae $A$, $1$ and $B$, as checked by the roots of $P$ below.

## 1. Parameters and coordinates

All displayed decimals are exact. Write $H$ for the model's parameter $h$. Set

$$
A=0.483192065,\quad B=1.049153416,\quad r=H=1,\quad K=100,\quad s=0.99022810793,
$$

$$
a=100/(AB),\qquad b=-0.99-1/A-1/B,\qquad m=0.99a(1-A/100)(1-B/100).
$$

For each nominal parameter $p_0$ take $p=p_0(1+\delta_p)$ with $|\delta_p|\le\rho=22/10^{20}$. This convention also covers negative $b$. Fix the time scale $c=AB/25$ throughout. The program calls this constant **h**.

Let $D=1+bx+ax^2$ and $z=1-y/(Hx)$. The checker verifies $b_0^2(1+\rho)^2<4a_0(1-\rho)$, hence $D>0$. Every trajectory enclosure satisfies $x>0$ and $z<1$, so $y>0$. Multiplying the original vector field by $cD$ preserves oriented orbits. Define

$$
M=cmHx^2,\quad W=csD,\quad P=cr(1-x/K)D-M,\quad U=P+Mz.
$$

The transformed field is $F=xU$, $G=(1-z)(U-Wz)$. Its divergence is $\theta=xP_x+M-W+(M+2W)z$. The section is $z=0$ with downward crossings.

## 2. Two refinements

**Coefficient bounds.** Join the nominal and chosen tuples by $p(\lambda)=p_0(1+\lambda\delta_p)$ for $0\le\lambda\le1$. For each uncollected monomial $L$ with $k$ varying factors, including at most one reciprocal $1/K$, the product rule gives

$$
|\partial_\lambda L|\le k\,u\,|L(0)|,\qquad
u=\rho(1+\rho)^3/(1-\rho)^2.
$$

Each ordinary relative factor has derivative bounded by $\rho$. The reciprocal contributes at most $\rho/(1-\rho)^2$ when differentiated and $1/(1-\rho)$ otherwise. There are at most three factors. Integrating gives the same bound on the change from nominal. The fixed scale $c$ contributes no derivative.

| Polynomial divided by $c$ | Terms grouped by power of $x$ | Factor counts in the same order |
|---|---|---|
| $P/c$ | $r$ · $rb,-r/K$ · $ra,-rb/K,-mH$ · $-ra/K$ | 1 · 2,2 · 2,3,2 · 3 |
| $M/c$ | $mH$ at degree two | 2 |
| $W/c$ | $s$ · $sb$ · $sa$ | 1 · 2 · 2 |

The arrays **dP**, **dM**, **dW** sum the absolute bounds within each degree. This avoids charging every term the same four-factor allowance.

**Transverse forcing.** In coordinates $(x,50z)$ let $f=(F,50G)$. Differentiating at fixed position and expanding the determinant gives

$$
\det(f,\partial_\lambda f)
=50x(1-z)\left[U(\partial_\lambda U-z\partial_\lambda W)-(U-Wz)\partial_\lambda U\right]
=50x(1-z)z(W\partial_\lambda U-U\partial_\lambda W).
$$

At the section this forcing vanishes exactly. Bounding the two products separately before cancellation loses that fact. On the entire tube we bound $|\partial_\lambda U|$ by the bounds for $P$ and $M$ combined with $|z|$, and enlarge the nominal magnitudes of $W,U$ by their change bounds. The checker takes the smaller of this estimate and the direct determinant estimate. We establish the radius with both refinements together. We do not claim either is necessary or that the radius is optimal.

## 3. From error bounds to a first return

The checker uses integers and rational intervals. On each unit step **jet** constructs degree-40 polynomials at scale $10^{80}$. It subtracts their derivatives from the full polynomial field through degree 160. The absolute residual coefficient sums bound both defects throughout the step, including rounding. In coordinates $(x,z/w)$ the largest eigenvalue of the symmetric part of the nominal Jacobian is bounded by

$$
\max(J_{11},J_{22})+\tfrac12|wJ_{12}+J_{21}/w|.
$$

Here $J$ is the Jacobian in $(x,z)$. A change of weight multiplies the previous error bound by $\max(1,w_{\rm old}/w)$. The checker adds the scaled defects and multiplies by an upper bound for exponential growth, using $e^t\le(1-t/32)^{-32}$ for $t<32$.

For the parameter and starting-section variation $v$ in $(x,50z)$, write $q=\det(f,v)$ and $\alpha=(f\cdot v)/|f|^2$. The variational equation gives

$$
\dot q=\theta q+\det(f,\partial_\lambda f),\qquad
v=\alpha f+q(-f_2,f_1)/|f|^2.
$$

Differentiating $\alpha$ bounds $|\dot\alpha|$ by
$( (|J^*_{11}-J^*_{22}|+|J^*_{12}+J^*_{21}|)|q|+|f\cdot\partial_\lambda f| )/|f|^2$
with $J^*$ the actual scaled Jacobian. The checker requires a positive lower bound for squared speed. It uses the maximum divergence for within-step growth and the enclosed divergence integral to carry initial area to the next step. The tube must strictly contain the resulting errors, closing the estimate by first exit.

Whenever the tube can meet $z=0$, **hits** requires a strict sign for $G$. Endpoint signs isolate one upward crossing followed by the first downward return. At a crossing, differentiating the crossing time removes the parallel component, giving $|dx_{\rm hit}/d\lambda|=|q|/(50|G|)$. The residual in $z$ divided by the lower bound on $|G|$ also bounds the crossing-time error used in the divergence integral.

## 4. Certificate and interpretation

For each disjoint section interval the checker brackets a zero of return displacement by opposite endpoint signs. Transversality gives continuity. Each fixed point returns at its first downward crossing, so two such fixed points cannot represent the same orbit. At a periodic orbit the transverse multiplier is $\exp(\int\theta\,dt)$. The integral bounds below cover the full starting interval, rounded outward. The signs exclude neutral cycles and establish isolation.

| Increasing section center | Left / right displacement | $10^9$ times log multiplier | Stability |
|---|---|---:|---|
| 1 | − / + | [327353216, 327368695] | Repelling |
| 2 | − / + | [1375659, 1579240] | Repelling |
| 3 | + / − | [−490342, −377847] | Attracting |
| 4 | − / + | [488563, 514546] | Repelling |
| 5 | + / − | [−1850845, −1846340] | Attracting |

The closest endpoint enclosure to zero is on interval 2, with absolute displacement above $2.07\times10^{-14}$. This small margin makes rigorous error accounting consequential. The result concerns a very narrow mathematical neighborhood. It does not establish persistence under typical ecological measurement errors.

Run **python3.12 -I run.py** with assertions enabled. All inputs are embedded. Compare the ten endpoint signs and five integral intervals above with the output. The last line gives **{"interval":["5","5"]}** up to whitespace. It counts the five certified branches and leaves open whether other cycles exist.
