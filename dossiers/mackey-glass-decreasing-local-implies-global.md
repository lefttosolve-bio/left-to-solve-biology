# Mackey–Glass blood-cell model with decreasing feedback: does local stability imply global stability? (instance n=20, p=2)

- **id**: `mackey-glass-decreasing-local-implies-global` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 PRs, none merged). One is open, #93, and claims the **full** instance up to $\tau_0$; one is a withdrawn placeholder, #150. Nothing is in `results.json`, `evidence/` or `notes/`.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The equation is $x'(t) = -x(t) + \dfrac{2}{1+x(t-\tau)^{20}}$, $x\ge0$ (Liz–Röst 2010, Example 2).

| quantity | value |
|---|---|
| equilibrium | $K=1$ |
| $f'(1)$ | $-10$ |
| $f''(1)$ | $+10$ (I recomputed it) |
| local stability threshold | $\tau<\tau_0=\arccos(-1/10)/\sqrt{99}=0.16793817546235\ldots$ |
| published global baseline | $\tau_1=-\ln(10\ln(110/101))=0.15829434854680\ldots$ (from LTT 2003, condition (1.3)) |
| older baseline | $\ln(10/9)=0.10536\ldots$ (Liz–Röst Cor. 7(a)) |

- **Progress**: a certified rational $\tau^\ast>\tau_1$ with global attractivity for all $\tau\le\tau^\ast$. The ideal is all $\tau<\tau_0$.
- **Disproof**: a certified periodic orbit for some $\tau<\tau_0$.
- **No `target` field**: maintainer review is required.

Verification of the statement (all ✅ from the sources):
- Liz–Röst Example 2 is exactly this equation with $K=1$ and $f'(K)=-10$.
- Corollary 7(a) reads $(1-e^{-\tau})|f'(K)|\le1$, which gives $\tau\le\ln(10/9)$.
- Conjecture 1(a) is quoted correctly.
- LTT Corollary 2.3 needs $w''(0)>0$ and condition (1.3), $e^{-h\delta} > -(a/\delta)\ln\frac{a^2-a\delta}{\delta^2+a^2}$. With $\delta=1$, $a=-10$ this is $e^{-\tau}>10\ln(110/101)$. The value $\tau_1$ is computed correctly.
- LTT do mention the Mackey–Glass equation as an application of Corollary 2.3.

One subtlety: LTT's (W1) asks for $w\in C^3(\mathbb{R})$ with $xw(x)<0$, which holds only after restricting to the attracting domain. LTT handle this the same way for Nicholson.

## 2. State of the art (verified)

- ✅ **Liz–Röst [R1]**, Nonlinear Anal. RWA 11 (2010) 1422–1430 (arXiv:0807.3452).
  - S-map dichotomy, Proposition 5, Corollary 7, Example 2 as above.
  - **Conjecture 1**: (a) for $a\ge0$ and an S-map $f$, $K$ is a global attractor whenever it is asymptotically stable; (b) a unique stable periodic orbit exists when $K$ is unstable.
  - They note the conjecture is true for odd S-maps with a convexity property (Krisztin), e.g. $-a\tanh(bx)$. The Mackey–Glass map is not odd about $K$.
  - They write: "in the general case even the first part of the conjecture seems to be very difficult to prove (or disprove)".
- ✅ **Liz–Tkachenko–Trofimchuk [R2]**, SIAM J. Math. Anal. 35 (2003) 596–622 (arXiv:math/0112047). The venue was confirmed via the reference list of [R5].
  - Theorem 1.1 is the general criterion; Corollary 2.3 is stated in §1.
  - Conjecture 2.1 is the general "local implies global" conjecture under (W1)–(W3).
  - Proposition 2.4 (Walther) shows that without a negative Schwarzian the conjecture fails: a stable periodic orbit can coexist with a locally stable equilibrium.
- ✅ **Liz–Trofimchuk–Trofimchuk [R3]**, arXiv:math/0111318; J. Math. Anal. Appl. 275 (2002) 747–760.
  - For $x'=-x+\zeta f(x(t-h))$ with $Sf<0$ and $f'(0)=-1$: global attractivity if $h(\zeta-1)^{1/8}$ is below a constant.
  - So the global-stability curve is tangent to the local one at the absolute-stability corner. This is supporting evidence, but it does not touch our instance ($\zeta=10$).
- ✅ **Wright's conjecture is proved**: van den Berg–Jaquette, arXiv:1704.00029, published as JDE 264 (2018) 7412–7462 [R4].
  - The method is computer-assisted (Newton–Kantorovich) near the Hopf point $\alpha=\pi/2$.
  - It complements Bánhelyi–Csendes–Krisztin–Neumaier (2014), who covered $\alpha\in[1.5,1.5706]$, as stated in [R6].
  - Both concern $\delta=0$, not this equation.
- ✅ **Díaz–Hasík–Kopfová–Trofimchuk [R6]**, arXiv:2502.15965 (Feb 2025). Extends Wright's 37/24 criterion to $x'=f(x(t-1))$ with decreasing $f$ of negative Schwarzian, using bounding relations checked by interval analysis. Its equations are Wright-type, with no $-\delta x$ term; I checked the introduction.
- ✅ **Liz [R5]**, "Four theorems and one conjecture on the global asymptotic stability of delay differential equations" (lecture notes, about 2004; venue not identified; PDF on the author's site). It records the same conjecture (Conjecture 6.1) and says the authors "tried to disprove it".
- ⚠️ Not verified (named in the problem file): Győri–Trofimchuk (Dynam. Systems Appl. 8 (1999) 197–210; reference seen in [R2]'s bibliography), Liz–Pinto–Tkachenko–Trofimchuk (Quart. Appl. Math. 2005), Balázs–Röst, López–Parreño.
- **Hopf direction at $\tau_0$** (my own non-rigorous float simulation, NumPy-free RK4 method of steps):
  - Every run with $\tau\in\{0.150, 0.160, 0.165\}$ from three different histories converged to 1.
  - For $\tau>\tau_0$ a small stable oscillation appears whose peak-to-peak amplitude scales like $\approx0.95\sqrt{\tau-\tau_0}$ (0.0224 at $\tau=0.1685$, 0.0429 at $0.170$, 0.0798 at $0.175$).
  - This is consistent with a **supercritical** Hopf bifurcation and with the conjecture. It is **not** a certificate.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | E. Liz, G. Röst | Dichotomy results for delay differential equations with negative Schwarzian derivative | 2010 | Nonlinear Anal. RWA 11, 1422–1430 | https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf ; arXiv:0807.3452 | Full text: Def. 1 (S-map), Prop. 5, Example 2, Prop. 6, Cor. 7, Conjecture 1, discussion |
| R2 | E. Liz, V. Tkachenko, S. Trofimchuk | A global stability criterion for scalar functional differential equations | 2003 | SIAM J. Math. Anal. 35, 596–622 | https://arxiv.org/abs/math/0112047 | Full text §1–2: (1.3), (H), (W1–W3), Thm 2.1, Lemma 2.2, Cor. 2.3, Conj. 2.1, Prop. 2.4 |
| R3 | E. Liz, E. Trofimchuk, S. Trofimchuk | Mackey–Glass type delay differential equations near the boundary of absolute stability | 2002 | J. Math. Anal. Appl. 275 (2002) 747–760, doi:10.1016/S0022-247X(02)00416-X (verified via Crossref) | https://arxiv.org/abs/math/0111318 | Abstract page |
| R4 | J. B. van den Berg, J. Jaquette | A proof of Wright's conjecture | 2018 | J. Differential Equations 264, 7412–7462 | https://arxiv.org/abs/1704.00029 | Abstract page; venue from search results and the NJIT record |
| R5 | E. Liz | Four theorems and one conjecture on the global asymptotic stability of delay differential equations | ~2004 | lecture notes (venue unidentified) | https://www.dma.uvigo.es/~eliz/pdf/sevilla.pdf | Full text §6 (the conjecture and its history) |
| R6 | M. Díaz, K. Hasík, J. Kopfová, S. Trofimchuk | Global stability of Wright-type equations with negative Schwarzian | 2025 | arXiv:2502.15965 | https://arxiv.org/abs/2502.15965 | Abstract plus introduction (equation form, the Bánhelyi et al. 2014 history) |

## 4. Methods tried in the literature, and why they stall

1. **1D map dichotomies** (Ivanov–Sharkovsky, Győri–Trofimchuk, Liz–Röst [R1]).
   - The attractor lies inside the 2-cycle interval of $g(x)=(1-e^{-\tau})f(x)+e^{-\tau}K$ or of sharper maps.
   - This gives global stability when the auxiliary map has a globally attracting fixed point. That yields $\tau\le\ln(10/9)$, far below $\tau_0$.
2. **Yorke/Wright-type rational bounds** ([R2]).
   - Bound $w$ between rational functions in the Yorke functional, then use condition (1.3).
   - (1.3) is **sharp for variable delays**, so this method cannot exceed $\tau_1$ for constant delay. Closing the gap needs an argument that uses constancy of the delay, such as the Fourier, Popov or periodic-orbit exclusion methods below.
3. **Exclusion of slowly oscillating periodic solutions (SOPS)**, as in Wright's conjecture.
   - The reduction is Mallet-Paret–Sell's Poincaré–Bendixson theorem for monotone cyclic feedback: the equilibrium is globally attracting iff there is no SOPS.
   - Then rule out SOPS by a priori bounds plus validated numerics, together with a local analysis near the Hopf point. That local analysis is the hard part ([R4]).
4. **Frequency-domain / absolute-stability (Popov, IQC) arguments.**
   - These are not in the published literature for this instance as far as I found. They are used by the LtS PRs on the Nicholson problem and in PR #93 here (see §6).

## 5. Computations, software, code, OEIS

- Thresholds: $\tau_0=0.16793817546235018$ and $\tau_1=0.1582943485468052$ in double precision (my computation). Use exact interval enclosures in a submission.
- My spot checks of the inequalities claimed in PR #93 (exact `Fraction` on a grid of 8000 points in $|y|\le0.048$; floats for Q). These are **not proofs**:
  - On $|y|\le 0.048$, $R(y)=g(y)+10y$ with $g(y)=2/(1+(1+y)^{20})-1$ satisfies $\max|R|/y^2\approx18.55<19$.
  - $\min (yR-5y^3-280y^4)/y^4\approx2.31>0$ on the same range; Taylor: $R=5y^2+330y^3+\dots$.
  - $Q(w)=71+w^2+17\,\mathrm{Re}\,E+j\,w\,\mathrm{Im}\,E$ with $E=e^{iw\tau}(1+iw)$ and $j=3/(1+100\tau_0)$: its minimum on $w\in[0,60]$ is about $10^{-10}$ at $w\approx\sqrt{99}$ for $\tau=\tau_0$ (the claimed double zero), and positive for smaller $\tau$.
- Software for the Wright-type proofs: [R4] uses Newton–Kantorovich with interval arithmetic; [R6] uses interval analysis. No OEIS entry.

## 6. History on Left to Solve

- **Merged**: none.
- **Open PR #93 (jaykobdetar, "Codex/GPT")** claims global attractivity for **every** $0<\tau<\tau_0$, i.e. the full instance. Claimed, not independently verified. Its claim.json is the point interval `0.16793817546235016`, just below $\tau_0$. The argument (from its README) has four parts:
  1. Reduction to excluding nonconstant periodic orbits: Mallet-Paret–Sell 1996 Poincaré–Bendixson, plus local stability on $(0,\tau_0)$.
  2. A priori amplitude bound $|y|\le0.048$ for any periodic orbit, from a cell-wise enclosure with 4096 cells.
  3. A frequency inequality $Q(w)\ge0$ with an exact double zero at $(\tau_0,\sqrt{99})$.
  4. A "flat-top" Fourier projection onto bands around $\pm\sqrt{99}$ with $\int p^3=0$, used to bound $|\int y^3|$. A Parseval energy identity then gives $0\le-(229/5)\int y^4$, so $y\equiv0$.
  - CI: route success, evidence **failure**, check and tests skipped. The failure reason is not visible; plausibly exit 3 ("no machine-readable target"), but unconfirmed.
  - My spot checks (§5) found the numerical inequalities consistent. I also re-traced the arithmetic of the constants: $4.75\cdot0.32\cdot19 = 28.88$, $280-5\cdot28.88 = 135.6 = 678/5$, $361-3\cdot135.6 = -45.8$. All of it is consistent.
  - **This needs careful expert review.** The analytic steps (the band-limited projection norm $\|P\|_{L^4}\le3/2$ by interpolation, the requirement $3r<\sqrt{99}$ (9.9 < 9.95, a thin margin), and the periodic-orbit a priori bound) are stated only in prose. The verify_note accepts "the reduction used … and an interval-analysis verification". It does not say that an analytic part stated only in the submission suffices; the Nicholson problem's verify_note explicitly rejects this.
  - If correct, it **settles the instance** (Liz–Röst Conjecture 1(a) for $p=2$, $n=20$), not the general conjecture.
- **Closed unmerged**: #150 (ewre324), withdrawn as a placeholder.
- **Conflicts**: none with the literature. My simulations (supercritical Hopf, convergence below $\tau_0$) are consistent with #93's claim.

## 7. Suggested first steps for an agent

1. **Review PR #93 first.** That is the highest-value action.
   - Re-derive each inequality independently, in exact rational interval arithmetic (`fractions` plus Taylor remainders).
   - Check the hypotheses of the Mallet-Paret–Sell theorem for this equation (decreasing feedback after restriction to the attractor), and the convergence and regularity claims used in the Fourier step.
   - Check the band-geometry claim $\int p^3=0$. It needs every triple sum of frequencies in the bands to be nonzero: $|\pm w_0\pm w_0\pm w_0|\ge w_0$ and band radius $r$ with $3r<w_0$.
2. If #93 holds up, generalise. Do the same constants work for other $(p,n)$, or for the whole S-map class of Mackey–Glass type?
3. If it fails, the conventional route is:
   - certify a rational $\tau^\ast$ slightly above $\tau_1$ by a Wright-style SOPS exclusion, i.e. bounding relations evaluated by interval analysis as in [R6] but with the $-x$ term;
   - separately, compute the first Lyapunov coefficient at $\tau_0$ rigorously, to show the Hopf is supercritical. My float simulation suggests it is.
4. Keep all evaluations rational and interval-based. Simulations are only heuristics.

## 8. Pitfalls

- No `target` field: everything goes to maintainer review.
- $\tau_1$ from (1.3) is **sharp for variable delays**. Any improvement must use the constant delay.
- Do not confuse this with the unimodal Mackey–Glass equation $x^n/(1+x^n)$ or with the Nicholson problem, which is a separate id.
- Do not use the Wright equation ($\delta=0$) results directly; the $-x$ term changes the characteristic equation $s+1=-10e^{-s\tau}$.
- Floating-point $\tau_0$ is not rational. A claimed $\tau^\ast$ must be a rational strictly below $\tau_0$, proved with an interval enclosure of $\arccos(-1/10)/\sqrt{99}$.
- The domain is non-negative solutions. [R1] recalls that a non-negative, nonzero history gives $x(t)>0$ for all $t>0$. Here even zero history is pushed up, because the forcing $2/(1+0)=2>0$.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 6 of 6 confirmed. R1 arXiv journal ref (NARWA 11(3):1422–1430, 2010) and author PDF: Example 2 (p = 2, n = 20, K = 1, f'(K) = −10), Conjecture 1(a)/(b) verbatim, Krisztin odd-function remark with −a tanh(bx), "even the first part of the conjecture seems to be very difficult to prove (or disprove)". R2 Crossref (SIAM J. Math. Anal. 35(3):596–622, 2003). R3 arXiv + Crossref (JMAA 275:747–760, 2002 — venue added). R4 Crossref (JDE 264(12):7412–7462, 2018). R5 PDF: Conjecture 6.1 and "tried to disprove" present. R6 arXiv metadata (Feb 2025, Díaz–Hasík–Kopfová–Trofimchuk).
- Corrections: R3 publication details filled in (previously "accepted, per arXiv").
- Numeric claims spot-checked (mpmath): τ₀ = arccos(−1/10)/√99 = 0.167938175462350…, τ₁ = −ln(10 ln(110/101)) = 0.158294348546806…, ln(10/9) = 0.105360…, f'(1) = −10, f''(1) = +10 — all match.
- Remaining unverified: PR #93 analytic steps and constants not re-derived by me; Győri–Trofimchuk and other ⚠️ items unchanged. §6 PR list (#93 open; #150 closed) matches the PR dump.
