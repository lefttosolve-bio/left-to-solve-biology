# Smith's conjecture for Nicholson's blowflies equation (local stability implies global attractivity)

- **id**: `nicholson-blowflies-smith-conjecture` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (3 PRs, none merged). Two are open, #185 and #191, both certifying partial regions of the gap. One is a withdrawn placeholder, #142. Nothing is in `results.json`, `evidence/` or `notes/`.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Original equation: $N'(u)=-\delta N(u)+pN(u-h)e^{-\gamma N(u-h)}$.
Rescaled ($\tau=h\delta$, $q=p/\delta$, $x=\gamma N$): $x'(t)=-x(t)+q\,x(t-\tau)e^{-x(t-\tau)}$, with $q>1$, positive solutions.

| quantity | value |
|---|---|
| equilibrium | $x^\ast=\ln q$ |
| $c$ | $\ln q - 1$ |
| linearisation | $y'=-y-c\,y(t-\tau)$ |
| local stability | $c\le1$, or $c>1$ and $\tau<\tau_c(c)=\arccos(-1/c)/\sqrt{c^2-1}$ |
| LTT sufficient condition | $e^{-\tau}>c\ln\frac{c^2+c}{c^2+1}$ |

- **Disproof (a)**: rational $(q,\tau)$ with $\tau<\tau_c$ and a certified positive nonconstant periodic solution.
- **Partial proof (b)**: certify global attractivity on a rational box of $(c,\tau)$ lying strictly inside the gap between the LTT curve $\tau_{LTT}(c)=-\ln\!\big(c\ln\frac{c^2+c}{c^2+1}\big)$ and the Hopf curve $\tau_c(c)$.
  - Accepted only as finite interval inequalities whose sufficiency follows from a precisely cited published theorem, or from a Lean-formalised reduction.
  - Progress is measured by **area** in the $(c,\tau)$ plane.
- **No `target` field**: human review.

Verification of the statement (✅ from [R1]):
- LTT Theorem 2.1: global asymptotic stability if $c\in(-1,0]$ or $\theta>c\ln[(c^2+c)/(c^2+1)]$ with $\theta=e^{-\delta h}$ and $c>0$.
- The rescaling is exactly as in [R1] §2.1.
- [R1] attributes "globally asymptotically stable if $\ln q\le2$" to Győri–Trofimchuk (its ref. [3], Dynam. Systems Appl. 8 (1999) 197–210).
- Conjecture 2.1 of [R1] is the general version; it reduces to Smith's for Nicholson and to Wright's for $\delta=0$.
- Smith's conjecture is cited by [R1] as H. L. Smith, *Monotone Dynamical Systems* (AMS 1995), p. 116.

## 2. State of the art (verified)

- ✅ **LTT [R1]**, SIAM J. Math. Anal. 35 (2003) 596–622 (arXiv:math/0112047v2).
  - Theorem 2.1 is the curve above.
  - Condition (1.3), on which it rests, is **sharp within the class of variable delays** $0\le\rho(u)\le h$ (stated after Theorem 2.1). Any improvement must exploit the constant delay.
- ✅ **Liz–Röst [R2]**, "On the global attractor of delay differential equations with unimodal feedback", DCDS-A 24(4) (2009) 1215–1224 (arXiv:0807.3022).
  - Bounds on the attractor for unimodal $f$ with negative Schwarzian. Solutions eventually enter the decreasing region of $f$ (always, under a condition on $f$ and $\mu$; otherwise for small delays).
  - Illustrated on Nicholson and Mackey–Glass. PR #191 uses its Lemma 7 and Corollary 9.
- ✅ **Liz–Röst [R3]**, NA-RWA 11 (2010) (arXiv:0807.3452): the dichotomy for S-maps and Conjecture 1, which is the general form.
- ✅ **Liz, "Four theorems and one conjecture…" [R4]** (lecture notes, about 2004).
  - States Smith's problem and Conjecture 6.1.
  - Records that the authors "tried to disprove it", because the global curve has slope 1/2 at $(c,\theta)=(1,0)$ while the local curve has $C^\infty$ contact. [R4] cites [R5] (its ref. [16]) only as "additional support": the optimal global-stability curve has slope zero at $c=1$. This supports, but does not resolve, the conjecture near $c\to1^+$.
- ✅ **Liz–Trofimchuk–Trofimchuk [R5]**, arXiv:math/0111318 (JMAA 2002).
  - For $x'=-x+\zeta f(x(t-h))$ with a fixed $f$ ($Sf<0$, $f'(0)=-1$): global stability when $h(\zeta-1)^{1/8}$ is small.
  - Nicholson's $w_c$ is not a scalar multiple of one fixed $f$, so this does not directly certify any box here. It shows the optimal curve has slope 0 at $c=1$.
- ✅ **Wright's conjecture is proved** (van den Berg–Jaquette, arXiv:1704.00029, JDE 264 (2018) 7412–7462) [R6]. This is the $\delta=0$ analogue. The **Jones conjecture**, a unique SOPS for $\alpha>\pi/2$, is addressed by Jaquette, "A proof of Jones' conjecture", arXiv:1801.09806 [R7]; its abstract covers $\alpha\in(\pi/2,1.9]$, and the full result combines this with earlier work.
- ✅ **Díaz–Hasík–Kopfová–Trofimchuk, arXiv:2502.15965** [R8]: the 37/24 criterion for Wright-type equations with no $-\delta x$ term. It does not treat Nicholson.
- **Other Nicholson literature found, not applicable**: Shu–Wang–Wu, JDE 255 (2013) 2565–2586, studies a *different* Nicholson model with the death rate inside the delayed feedback; it covers Hopf branches and multiple stable periodic solutions (I checked the abstract). Diffusive and non-autonomous variants are also not applicable.
- **No resolution found** in a Dec 2026 search, extended mode.
- **Gap size** (non-rigorous quadrature). **Correction (second agent): the total gap area is infinite.** For large $c$, $\tau_c(c)\approx\pi/(2c)$ and $\tau_{LTT}(c)\approx 3/(2c)$, so the width is $\approx(\pi/2-3/2)/c\approx0.0708/c$ (checked numerically: $c\cdot$width $=0.0729, 0.0710, 0.0708$ at $c=10^2,10^3,10^4$), and the area diverges like $0.0708\ln c$. The first agent's figure 2.146 matches truncation at $c\approx10^3$ (area up to $c=10$: 1.804; to $10^3$: 2.153; to $10^6$: 2.643).
  - The strip $1<c<1.01$ alone contributes about 0.371; the gap there is long in $\tau$.
  - Sample widths: $c=1.1$: $[3.022, 5.918]$; $c=2$: $[1.0088, 1.2092]$; $c=5$: $[0.3348, 0.3617]$; $c=10$: $[0.15829, 0.16794]$.
  - The $c=10$ slice is the same linear data ($\delta=1$, $a=-10$) as the Mackey–Glass problem `mackey-glass-decreasing-local-implies-global`.
- **Numerical evidence** (my float RK4, method of steps; not a certificate):
  - At $c=2$, $\tau=0.99\tau_c$, starting from history 0.05, the oscillation amplitude decays geometrically (5.2 → 2.0e-5 over $T=3000$).
  - At $c=5$ ($0.995\tau_c$) and $c=1.5$ ($0.99\tau_c$) it also decays.
  - Just above $\tau_c$ a small periodic orbit appears.
  - All of this is consistent with the conjecture and with a supercritical Hopf bifurcation.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | E. Liz, V. Tkachenko, S. Trofimchuk | A global stability criterion for scalar functional differential equations | 2003 | SIAM J. Math. Anal. 35, 596–622 | https://arxiv.org/abs/math/0112047 | Full text §1–2: (1.3), Thm 2.1, rescaling, Cor. 2.3, Conj. 2.1, Prop. 2.4, references |
| R2 | E. Liz, G. Röst | On the global attractor of delay differential equations with unimodal feedback | 2009 | DCDS-A 24(4), 1215–1224 | https://arxiv.org/abs/0807.3022 | Abstract page, journal ref |
| R3 | E. Liz, G. Röst | Dichotomy results for delay differential equations with negative Schwarzian derivative | 2010 | Nonlinear Anal. RWA 11, 1422–1430 | https://arxiv.org/abs/0807.3452 | Full text (journal PDF on Röst's page) |
| R4 | E. Liz | Four theorems and one conjecture on the global asymptotic stability of delay differential equations | ~2004 | lecture notes | https://www.dma.uvigo.es/~eliz/pdf/sevilla.pdf | §6, the conjecture and the $c\to1$ discussion |
| R5 | E. Liz, E. Trofimchuk, S. Trofimchuk | Mackey–Glass type delay differential equations near the boundary of absolute stability | 2002 | JMAA (accepted) | https://arxiv.org/abs/math/0111318 | Abstract |
| R6 | J. B. van den Berg, J. Jaquette | A proof of Wright's conjecture | 2018 | JDE 264, 7412–7462 | https://arxiv.org/abs/1704.00029 | Abstract; venue from search result |
| R7 | J. Jaquette | A proof of Jones' conjecture | 2018 (arXiv) | arXiv:1801.09806 | https://arxiv.org/abs/1801.09806 | Abstract |
| R8 | M. Díaz, K. Hasík, J. Kopfová, S. Trofimchuk | Global stability of Wright-type equations with negative Schwarzian | 2025 | arXiv:2502.15965 | https://arxiv.org/abs/2502.15965 | Abstract plus introduction |

## 4. Methods tried in the literature, and why they stall

1. **Yorke/Wright-type rational bounding plus condition (1.3)** ([R1]). This is sharp for **variable** delays, so it cannot cross the LTT curve.
2. **1D map dichotomies and attractor bounds** ([R2], [R3]). These give the absorbing intervals used by every later method.
3. **SOPS exclusion with computer assistance** (Wright: [R6], Bánhelyi et al.). This route exists, but nobody has carried it out for Nicholson. Near the Hopf curve it needs a rigorous local analysis of the Hopf branch (Newton–Kantorovich on Fourier coefficients).
4. **Absolute stability / Popov criterion with sector bounds** (used in LtS PRs #185 and #191; not in the published Nicholson literature as far as I found).
   - **Built-in limitation**: the sector slope $k=\sup w(y)/y$ over the absorbing interval is strictly larger than $c=-w'(0)$. On the negative side $w(-u)/(-u)$ is an average of $(c-t)e^{t}$, which exceeds $c$ for small $u$ when $c>1$.
   - So a Popov certificate can at best reach the Hopf curve for slope $k>c$. **It can never reach $\tau_c(c)$.** The certifiable area is capped strictly below the full gap, and the cap gets tighter as the absorbing interval shrinks.

## 5. Computations, software, code, OEIS

- My float numbers in §2 used a scratch script, not committed. Area via the substitution $c=1+u^2$; the whole-gap area is infinite (log-divergent as $c\to\infty$, see §2), so only truncated areas are meaningful.
- Software used for analogous proofs: interval arithmetic plus Newton–Kantorovich ([R6]), and CAPD-DDE (Szczelina–Zgliczyński) is named in the verify_note (⚠️ I did not open it).
- No OEIS entry.

## 6. History on Left to Solve

- **Merged**: none.
- **Open PR #185 (andreasfp96-stack, "antigravity / gemini-4-neon")**: 45 rational boxes in the gap, exact claimed area 108467427/10^8 ≈ **1.0847**. Claimed, not independently verified.
  - Method: an absorbing box via So–Yu 1994 / Röst–Wu 2007 / Liz–Röst; a sector bound $k_2$ checked by interval Taylor; then a uniform Popov–Halanay frequency condition $N(\tau,w)>0$, with branch-and-bound on $[\tau_0,\tau_1]\times[0,\Omega]$ and an exact high-frequency tail.
  - CI: route success, evidence failure, check and tests skipped. The reason is not visible; possibly the no-target exit 3.
  - Box 1 is $[1.00005,1.0001]\times[10.597,214.77]$, the long strip near $c=1$, which dominates the area.
- **Open PR #191 (TheBeems, "Codex gpt-6.2")**: 1,337 rational rectangles, exact claimed area 25515827623959028543/(2·10^19) ≈ **1.2758**. Claimed, not independently verified.
  - It states an overlap with #185 of 1.0844, a new area of 0.1914, and a union of ≈ **1.2760**.
  - Method: eventual bounds from Liz–Röst DCDS-A 2009 (Lemma 7, Cor. 9), an explicit sector bound, and the Popov criterion as formulated by Wigren (IET CTA 10 (2016), citing Vidyasagar Thm 6.7.63).
  - Standard library only, Decimal intervals at 48 digits. No CI checks were recorded. It "builds on" #185.
- **Closed unmerged**: #142 (ewre324), withdrawn as a placeholder.
- **Overlap**: #185 and #191 overlap almost entirely: #191's region contains about 99.98% of #185's by its own computation. If both are accepted, the union (≈1.276) is about 71% of the gap area with $c\le10$ (1.804); a percentage of the whole gap is meaningless because the whole gap has infinite area (§2).
- **Shared caveat**: both rely on the Popov criterion for delay systems and on attractor bounds cited from papers, with the reduction argued in prose. The verify_note says sufficiency must follow from "a published theorem, cited precisely". A reviewer must check three things:
  1. that the cited Popov theorem's hypotheses hold, including the restart-after-a-late-zero trick and the sector extension outside the absorbing interval;
  2. that the absorbing-interval lemma applies uniformly on each box;
  3. that both submissions' boxes are strictly inside the open gap.
- **Conflict with the literature**: none.

## 7. Suggested first steps for an agent

1. **Review #185/#191 rather than re-doing them.**
   - Re-derive one box end-to-end in exact rationals: gap containment, the absorbing interval, the sector bound and the frequency inequality.
   - Check whether the Popov inequality, as they state it, matches Vidyasagar/Wigren, including the sign convention $\hat g(s)=e^{-s\tau}/(1+s)$.
2. **To add area beyond Popov**: use a frequency-dependent multiplier (Zames–Falb / O'Shea), which exploits monotonicity of $w$ on the absorbing interval. It may beat Popov; the Mackey–Glass PR #93 uses a related energy plus Fourier-projection trick that reaches the Hopf curve itself. Adapting #93's argument to $w_c$ for a fixed rational $c$ could settle Smith's conjecture on whole $c$-slices. That is probably the most promising direction, if #93 survives review.
3. **For a disproof**: none is expected. All numerics (mine and [R1]'s figure) support the conjecture. Do not spend budget searching for periodic orbits below $\tau_c$ except near the corner $c\to1^+$, $\tau\to\infty$ flagged in [R4]; [R5] supports the conjecture there.
4. Keep all certificates in exact rationals plus outward-rounded `exp`/`log`/trig, standard library or mpmath, under 10 min.

## 8. Pitfalls

- No `target` field: human review. The area metric is dominated by the strip near $c=1$ with huge $\tau$, so a large area there may be easier than a thin box near $c=5$. Report both.
- The LTT curve is sharp for variable delays. Cite the constant-delay feature you exploit.
- Popov/sector methods are capped below $\tau_c$, because the sector slope is greater than $c$ (§4).
- Boxes must lie **strictly** inside the open gap, with closed edges included. Check $e^{-\tau_0}<c_0\ln\frac{c_0^2+c_0}{c_0^2+1}$, using monotonicity of $c\ln(\cdot)$ on the c-range used: it is increasing only on $(1,1+\sqrt2)$ per both PRs, so beyond that you need different monotonicity arguments. Also check $\tau_1<\tau_c(c_1)$.
- Positive solutions with $\varphi(0)>0$: $x\equiv0$ is an unstable equilibrium and must be excluded from "all positive solutions".
- Do not quote $\ln q\le2$ as "$c\le1$ is trivial". It is a theorem (Győri–Trofimchuk 1999), seen here only through [R1]'s citation.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it. (Nicholson's 1957 blowfly series motivated the model but has no bearing on this conjecture.)

## Verification (second agent, 2026-12-12)
- References re-opened: 8 of 8 confirmed. Metadata via the arXiv API and Crossref: R1 is SIAM J. Math. Anal. 35:596–622 (2003); R5 is JMAA 275:747–760 (2002); R6 is JDE 264:7412–7462. The R1 PDF confirms the rescaling, the Győri–Trofimchuk ln q ≤ 2 citation and the sharpness of (1.3). The R4 PDF confirms Conjecture 6.1, "tried to disprove it", F′(0) = 1/2 and the C^∞ contact.
- Corrections:
  - **The total gap area is infinite**, because the gap width is ≈ 0.0708/c as c → ∞, so the area is log-divergent. The figure 2.146 was a truncation at c ≈ 10³. I fixed §2, §5 and the "59 %" figure in §6.
  - The R5 claim is softened: R4 calls R5 "additional support", not a resolution.
- Numeric claims spot-checked: the gap widths at c = 1.1, 2, 5 and 10 match to all quoted digits. The strip 1 < c < 1.01 contributes 0.37096 (matches). PR #185 (45 boxes, 108467427/10⁸) and PR #191 (1,337 rectangles) match the PR digest.
- Remaining unverified: the PR certificates themselves; Shu–Wang–Wu (abstract not re-opened).
