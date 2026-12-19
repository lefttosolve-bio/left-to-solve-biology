# `eden-fpp-time-constant-z2`: Certified Two-Sided Enclosure $0.400441915478 \le \mu(e_1) \le 0.408987271516$

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

## Summary of Result

We certify that the axial time constant $\mu(e_1) = \lim_{n \to \infty} T(0, n e_1) / n$ of rate-one exponential ($\operatorname{Exp}(1)$) first-passage percolation on $\mathbb{Z}^2$ (equivalently $1/\mu(e_1)$ is the axial asymptotic speed of the 2D Eden / Richardson growth model) satisfies the exact rational enclosure:

$$\frac{1863520664353252602576328142718996111826150}{4653660349536068961170561156021785991104881} \;\le\; \mu(e_1) \;\le\; \frac{100000000000000000}{244506386786418781}$$

which strictly implies the 12-digit decimal enclosure claimed in `claim.json`:

$$0.400441915478 \;\le\; \mu(e_1) \;\le\; 0.408987271516$$

- **Interval width:** $0.008545356038$ (**95.79% narrower** than the classical benchmark $0.30 \le \mu(e_1) \le 0.503$ of Alm & Parviainen, *Combin. Probab. Comput.* 11(5), 2002; Monte Carlo estimate $\mu(e_1) \approx 0.4041702$, Alm & Deijfen 2015).
- **Zero floating-point trust in the conclusion:** `run.py` is completely self-contained (both exact integer witnesses embedded via `zlib` + `base85`, no external files, no network, no multiprocessing) and certifies every structural condition, cone/attachment inequality, law normalization, and non-pruned block contact in **exact arbitrary-precision Python `int` and `fractions.Fraction` arithmetic**.

---

## Sound Higham Interval & Tight-Cluster Screening Architecture

Exhaustive block verification over all `(Near, Far, High, Blank)` law pairs spans $\sim 10^9$ bilinear contacts across 113 lower-bound blocks and 2,486 upper-bound blocks. To run comfortably inside the 1-CPU / 10-minute / 2 GB sandbox **without weakening mathematical rigor**, `run.py` uses a two-stage exact-fallback verifier:

1. **Exact matrix construction error envelope (`ERR_F = 1e-11`):**
   Whenever a block matrix $M$ ($C$, $T_2$, or $T_3$) is screened in IEEE-754 `float64` (unit roundoff $u = 2^{-53} \approx 1.11 \times 10^{-16}$), `run.py` computes the nonnegative companion matrix $M_{\text{abs}}$ using entrywise absolute values of every factor. By Higham (*Accuracy and Stability of Numerical Algorithms*, Lemma 3.5), for two chained inner products of length $k \le 180$ with input conversion error $\le 3u$, the entrywise error satisfies $|M_f - M_{\text{exact}}| \le (9 + 2k)u\, M_{\text{abs}} < 4.5 \times 10^{-14} M_{\text{abs}}$. Subtracting (for upper-bound nonnegativity checks) or adding (for lower-bound tolerance checks)
   $$E = \texttt{ERR\_F} \cdot (|M_f| + M_{\text{abs}}), \qquad \texttt{ERR\_F} = 10^{-11}$$
   provides a $> 200\times$ safety margin over worst-case IEEE-754 rounding.

2. **Sound nonnegative law-contraction and tight-cluster envelopes (`ERR_ENV = 1e-11`):**
   Every catalogue/far/near/high law $w$ is verified in exact integer arithmetic to be a nonnegative probability distribution ($w \ge 0$, $\sum_j w_j = 1$).
   - **Individual-law screening (Lower bound, plus Upper individual re-checks):** for any nonnegative vector $w \ge 0$ and any matrix/vector $V$ (inner dimension $k \le 219$, where $\gamma_{219} + 2u \approx 2.5 \times 10^{-14} \ll 10^{-11}$), adjusting $V$ entrywise to $V_{\text{lo}} = V - \epsilon_{\text{env}}|V|$ or $V_{\text{hi}} = V + \epsilon_{\text{env}}|V|$ ($\epsilon_{\text{env}} = 10^{-11}$) satisfies, even after IEEE-754 rounding:
     $$\mathrm{fl}\!\left(w \cdot (V - \epsilon_{\text{env}}|V|)\right) \;\le\; w_{\text{exact}} \cdot V_{\text{exact}} \;\le\; \mathrm{fl}\!\left(w \cdot (V + \epsilon_{\text{env}}|V|)\right).$$
     For the lower-bound tolerance comparison against `tol / S`, the screening threshold is additionally tightened downward to $\texttt{tol\_screen} = (1 - \epsilon_{\text{env}})\,\mathrm{fl}(\texttt{tol}/S) - 10^{-30}$.
   - **Tight $L_1 \le 0.01$ cluster screening (Upper bound):** the 828 nonnegative catalogue laws are partitioned deterministically into 313 tight clusters $g$ of $L_1$ diameter $\le 0.01$ (verified by exact assertion to partition all 828 laws without omission), with padded entrywise envelopes
     $$w^{\min}_{g, j} = (1 - \epsilon_{\text{env}})\min_{w \in g} w_j, \qquad w^{\max}_{g, j} = (1 + \epsilon_{\text{env}})\max_{w \in g} w_j \qquad (\epsilon_{\text{env}} = 10^{-11}).$$
     Splitting any matrix $V = V_+ + V_-$ ($V_+ = \max(V, 0)$, $V_- = \min(V, 0)$) guarantees $\mathrm{fl}(w^{\min}_g V_+ + w^{\max}_g V_-) \le w_{\text{exact}} \cdot V_{\text{exact}}$ for every member law $w \in g$ (including clamped left tails in shifted windows). For near boundary terms $T_2, T_3$, exact entrywise minima over each cluster are computed directly via `np.minimum.reduceat`. Any cluster pair failing $< 0$ is immediately expanded to all constituent individual laws and re-screened in padded `float64`.

3. **Exact arbitrary-precision `int` fallback:**
   Every individual `(Near, Far, High, Blank)` contact that fails to clear the strict padded `float64` screen is evaluated **literally in exact Python arbitrary-precision `int` arithmetic** against the exact integer threshold (`TOL_1` / `TOL_2` for lower, `0` for upper). Any exact violation raises `ValueError` and aborts verification.

---

## Part 1: Rigorous Lower Bound ($\mu(e_1) \ge 0.400441915478$)

### 1.1 Filled-Row Comparison and Jointly Optimized $(P, K)$ Operators
We use the two-coordinate (scalar + 1 auxiliary channel) filled-row comparison framework (`DEPTH = 1`, integer scale $D = 10^{22}$, $S = D^6$, law mass $M_{\text{law}} = 2 D^2$). A symmetric transition convolution $P$ (`SCALAR` and `AUX` on lags $0..9$, `CROSS` on lags $-9..9$ with extreme auxiliary taps zero and $\sum_{j=-9}^9 \text{SCALAR}_{|j|} = D$, $\min \text{SCALAR} > 0$) and two symmetric site-correction operators $K_0, K_1$ supported on 15 coordinates $\texttt{SITE} = [-6, -4, -2, -1, 0, 1, \dots, 10]$ are **jointly optimized** and certified in exact integer arithmetic to satisfy:

- **Input positivity:** for both tags $a \in \{-1, +1\}$, the scalar jumps of $P \delta_{0, a}$ are nonnegative and sum to $D$.
- **Site cone preservation:** for both masks $m \in \{0, 1\}$, all $x \in [-13, 16]$, $a \in \{-1, +1\}$, and $t \in [-3, 6]$,
  $$g(2t) - g(2t - 2) \;\ge\; |g(2t + 1)|, \qquad g = K_m P \delta_{x, a}.$$
- **Attachment nonnegativity:** $\langle D^2 \mathrm{blank} - K_m P\,\mathrm{blank},\; P \delta_{x, a} \rangle \ge 0$ over coordinates $[-6, 11]$.

These exact integer inequalities guarantee that every generated law in the 110 far laws, 156 near templates, and 110 high laws is a nonnegative probability measure of exact mass $2 D^2$ (`[2/4]` in `run.py`).

### 1.2 Gauge Augmentations (`A + B`, `rim_raw`, `rim_PP`)
In addition to the standard skew cancellation forms $Y_m, Z_m$ (22 coordinates $[-8..13]$) and standard 1-$P$ scalar shift $\texttt{SHIFT}$ (9 lags $k = 1..9$), the lower certificate incorporates three exact zero-boundary-error gauge families:

1. **Oriented Symplectic Bond-Flux Telescoping (`A` on $P a$, `B` on $a$):**
   For finite-range kernels $A_{(d, m, n)}$ on $P a$ ($D_A = 4$, 8 offsets `OFFS_A = [-4,-2,-1,0,1,2,4,6]`, 36 blocks) and $B_{(d, m, n)}$ on $a$ ($D_B = 2$, 6 offsets `OFFS_B = [-2,-1,0,1,2,4]`, 20 blocks), define the bond potential $F(r, t; a, b)$ vanishing whenever $|r.h - t.h| > D_A$ (or $> D_B$ for $B$) or when either row is blank/absent. Adding to every bond $y \in \{0, \dots, W\}$ of a finite row profile $r_1, \dots, r_W$:
   $$T_y := \frac{1}{2}\big[F(r_y, r_{y+1}; a_y, b_{y+1}) - F(r_{y-1}, r_y; a_{y-1}, b_y)\big] + \frac{1}{2}\big[F(r_{y+1}, r_y; b_{y+1}, a_y) - F(r_{y+2}, r_{y+1}; b_{y+2}, a_{y+1})\big]$$
   telescopes identically to $\sum_{y=0}^W T_y = 0$: every interior term $F(r_k, r_{k+1}; a_k, b_{k+1})$ enters with $+\frac{1}{2}$ at bond $k$ and $-\frac{1}{2}$ at bond $k+1$ (and symmetrically for the reversed orientation), while end-bond outer neighbors vanish. On each block, the $+\frac{1}{2}$ terms fold directly into $C$ (for $d \le D_A$, $d \le D_B$) and the $-\frac{1}{2}$ terms produce the linear boundary corrections $T_2, T_3$ on near outer neighbors $|h_{\text{nbr}} - h| \le D_A$.

2. **Zero-$P$ Aux-Aux Rim Commutators (`rim_raw`, 8 lags $s = 1..8$):**
   Let $V_s$ be the translation-invariant skew-symmetric ($V_s^T = -V_s$) shift acting strictly on the auxiliary channel: $(V_s f)_{2t+1} = f_{2(t+s)+1} - f_{2(t-s)+1}$, $(V_s f)_{2t} = 0$. Define the bilinear rim form $\mathrm{rim}_{\text{raw}}(a, b) = \sum_{s=1}^8 w_s \langle a, V_s b \rangle$. Because $\mathrm{blank}$ has zero auxiliary channel, $\mathrm{rim}_{\text{raw}}(a, \mathrm{blank}) = \mathrm{rim}_{\text{raw}}(\mathrm{blank}, b) = 0$ (zero effect on the drift rate). Along a row step $K_r P$, the telescoping increment is
   $$\mathrm{rim}_{\text{raw}}(a, K_r P b) - \mathrm{rim}_{\text{raw}}(K_r P a, b) = \sum_{s=1}^8 w_s \Big(\langle (-V_s a), K_r^{\text{site}} P b \rangle - \langle P a, K_r^{\text{site}} (V_s b) \rangle\Big)$$
   since $V_s$ annihilates the scalar half-line projection $D \cdot \mathbf{1}_{i \ge 2h,\; i \text{ even}}$.

3. **Two-$P$ Scalar-Scalar Rim Commutators (`rim_PP`, 4 lags $k = 1..4$):**
   Let $U_k^{(00)}$ be the scalar-channel skew shift $(U_k^{(00)} f)_{2t} = f_{2(t+k)} - f_{2(t-k)}$, $(U_k^{(00)} f)_{2t+1} = 0$. Define $\mathrm{rim}_k^{PP}(a, b) = \langle P a, U_k^{(00)} P b \rangle$. Because $(P\,\mathrm{blank})_{2t} \equiv D$, we have $U_k^{(00)}(P\,\mathrm{blank}) = 0$, so $\mathrm{rim}_k^{PP}(a, \mathrm{blank}) = 0$ while $\mathrm{rim}_k^{PP}(\mathrm{blank}, b) = 2 k D^2$ for every probability mixture $b$. Summing over $k = 1..4$ therefore shifts the total drift rate by exactly $+\sum_{k=1}^4 k\,\texttt{rim\_pp}[k-1] / D$, with symmetric finite-support site commutator $\langle P a, (K_r P U_k^{(00)} - U_k^{(00)} P K_r) P b \rangle$ (whose tail cancels identically because 1D scalar convolutions commute with $U_k^{(00)}$).

### 1.3 Block Verification and Exact Rational Readout
`run.py` verifies all **113 infinite-width blocks** (`2` end blocks $(0, m, -1)$ plus `111` interior blocks $(d, m, n)$ for $0 \le d \le 27$) across all `NN`, `NF`, `FN`, `FF` pairs (including blank and high laws) up to exact tolerance
$$\texttt{tol} = 15 \times 10^{111} = 1.5 \times 10^{-20} \, S.$$
The exact drift rate and step variance are:
$$\texttt{rate}_q = \frac{\sum_{k=1}^9 k\,\texttt{SHIFT}_{k-1} + \sum_{k=1}^4 k\,\texttt{rim\_pp}_{k-1}}{D} = \frac{24972364536189280797583}{10^{22}} \approx 2.497236453619,$$
$$\texttt{var}_q = \frac{2\sum_{k=0}^9 k^2\,\texttt{SCALAR}_k}{D} \approx 1.778621047957.$$
Choosing exact integers $L = 205451703081561$, $B = 27034100$, and $s = 1 / 907037$ (which `run.py` explicitly checks satisfy $20 < B < L$, $0 < s < 1$, $(B - 20)^2 \ge (2L + 1)\,\texttt{var}_q$, $27^{50} > 8 L \cdot 10^{50}$, and $r_c = \texttt{rate}_q + \frac{\texttt{tol}(2L+2)}{4S} > 0$) yields the exact rational lower bound:
$$\mu(e_1) \;\ge\; \left(1 - \frac{s}{2}\right)\left(1 - \frac{B}{L}\right)\frac{1}{r_c} - \frac{50}{L s} = \frac{1863520664353252602576328142718996111826150}{4653660349536068961170561156021785991104881} > 0.400441915478.$$

---

## Part 2: Rigorous Upper Bound ($\mu(e_1) \le 0.408987271516$)

### 2.1 Multi-Row Comparison and Jointly Optimized Lean-Legal $(P, K_0, \dots, K_{10})$
We use the multi-row comparison framework retaining up to 4 sites per row (`depth = 5`, `11` reachable occupancy masks `[8, 9, 10, 11, 12, 13, 14, 15, 0, 4, 6]`, $n = 3$ channels: 1 scalar + 2 auxiliary, `bottom = -3`, `low = -4`, `high = 4`, `last = 8`, `cutoff = 20`) at homogeneous high-resolution integer scaling (`D_steps = 10^16`, `siteScale = B = 10^17`, `scale = S = 10^17`, `markScale = A0 = 10^12`).

Both the 60-parameter symmetric transition walk kernel $P$ (`steps`, lags $e \in [-7, 7]$) and all 11 symmetric site operators $K_0, \dots, K_{10}$ (`sites`) are **jointly optimized** and certified in exact integer arithmetic (`[1/4]` in `run.py`) to satisfy every `Parameters.lean` (`dataOK` + `coneOK`) condition verbatim:
- **Walk symmetry, positivity, and endpoint auxiliary sparsity:** $T[0]_{00} > 0$, $\sum_{b=0}^{14} T[b]_{00} = D_{\text{steps}}$, $T[b]_{00} \ge 0$, $|T[b]_{ij}| \le D_{\text{steps}}$, $T[b]_{ij} = T[14-b]_{ji}$, and $T[0]_{ij} = T[14]_{ij} = 0$ for all $(i, j) \neq (0, 0)$ (required for high-regime stability).
- **Free monotonicity (45 checks):** $\mathrm{ext}(3e, a) \ge \mathrm{ext}(3(e-1), a)$ for all $a \in \{0, 1, 2\}$, $e \in [-7, 7]$.
- **Site cone preservation (27,225 exact integer checks):** for every mask $u \in \{0..10\}$, input position $x \in [-10, 14]$, input label $v \in \{0, 1, 2\}$, output position $t \in [-3, 7]$, and output label $\ell \in \{0, 1, 2\}$, $\texttt{cone\_fn}(\Delta_t g_0, g, \ell) \ge 0$.
- **Exact catalogue laws (828 laws):** every catalogue law $(x_{\text{out}} \in [-10, 14], u \in \{0..10\}, a \in \{0, 1, 2\})$ plus the 3 high-regime laws $(x_{\text{out}} = 15, u = 0, a \in \{0, 1, 2\})$ is exact nonnegative with exact total mass $M_{\text{cat}} = 6 B A_0^2 D_{\text{steps}}$.

### 2.2 Gauge Augmentations (`M0 + ML + MR`, `rim_raw`, `rim_PP`)
Alongside the standard auxiliary flux $Y_u$, raw flux $Z_u$, and 1-$P$ shift `shifts`, the upper certificate uses three exact zero-boundary-error gauge augmentations (the optional 1-site sub-harmonic potential `W_phi` is identically zero and asserted zero in `run.py`):

1. **Mask-Bit Oriented Symplectic Bond Flux (`M0 + ML + MR`, $D_A = 2$):**
   Let $D_{\text{jump}}$ be the 9-row linear map extracting 5 scalar jumps $(P a)_{3t} - (P a)_{3(t-1)}$ and 4 auxiliary components from the 10-coordinate window `OFFS_A = [-6, -3, 0, 3, 6, 7, 8, 9, 10, 11]`. Because $(P\,\mathrm{blank})$ is constant on scalar coordinates and vanishes on auxiliary coordinates, $D_{\text{jump}}(P\,\mathrm{blank}) = 0$ identically; `run.py` also explicitly asserts $D_{\text{jump}}(P \delta_{15, a}) = 0$ identically for all $a \in \{0, 1, 2\}$ and all $dh \in [-2, 2]$. For bond displacement $dh \in [-2, 2]$ and mask pair $(u, v)$, the $9 \times 9$ kernel
   $$M_J(dh, u, v) = M_0(dh) + \mathbf{1}_{|dh| \le 1}\sum_{k=0}^4 \Big(f_k(u)\, M_L(dh, k) + f_k(v)\, M_R(dh, k)\Big)$$
   (where $f_0..f_3$ are the 4 occupancy bits of `masks[u]` and $f_4 = \mathbf{1}_{u=7}$) telescopes identically to $\sum_{y=0}^W T_y = 0$ on every finite configuration, contributing $+\frac{1}{2}$ directly to $C$ (for $d \le 2$) and $-\frac{1}{2}$ to the near outer-neighbor boundary terms $T_2$ ($d \le 18$) and $T_3$.

2. **Zero-$P$ Aux-Aux Rim Commutators (`rim_raw`, 33 skew operators, $R_{\text{aux}} = 8$):**
   A translation-invariant skew-symmetric operator $V_{\text{aux}}$ ($V_{\text{aux}}^T = -V_{\text{aux}}$, verified explicitly in exact integers) acting strictly on the two auxiliary channels ($c \in \{1, 2\}$). Because $\mathrm{blank}$ and the half-line scalar projection have zero auxiliary components, $V_{\text{aux}}$ contributes $0$ to the speed and cancels identically across every separated contact ($d \ge 19$) via the sandwich identity $K_t P K_r = K_t P\,\mathrm{proj}_r$ and $V_{\text{aux}}\,\mathrm{proj}_r = 0$.

3. **Two-$P$ Scalar-Scalar Rim Commutators (`rim_PP`, 4 lags $k = 1..4$):**
   The bilinear form $\sum_{k=1}^4 w_k \langle P a, U_k^{(00)} P b \rangle$ yields the symmetric site commutator $-(U_k^{(00)} P K_u - K_u P U_k^{(00)})$ (`PP_EX` symmetry and support verified explicitly in exact integers), preserves exact separated-contact stability for $d \ge 19$, and shifts the exact lower bound on axial speed by $+\sum_{k=1}^4 k\,\texttt{rim\_pp}[k-1] / S$.

### 2.3 Exhaustive 2,486-Block Verification and Speed Bound
`run.py` verifies nonnegativity across all **2,486 pair blocks** (`66` symmetric blocks at $d = 0$ plus $20 \times 121 = 2{,}420$ blocks at $1 \le d \le 20$) over all `(Near, Far, High, Blank)` law pairs, certifying that the axial growth speed is at least
$$\texttt{speed}_q = \frac{\sum_{k} k\,\texttt{shifts}_{k-1} + \sum_{k=1}^4 k\,\texttt{rim\_pp}_{k-1}}{S} = \frac{244506386786418781}{100000000000000000} \approx 2.445063867864,$$
and therefore
$$\mu(e_1) \;\le\; \frac{1}{\texttt{speed}_q} = \frac{100000000000000000}{244506386786418781} < 0.408987271516.$$

---

## Verification, Positive-Control Audits, and Reproduction

### Official Sandbox Check
From the root of `lefttosolve-bio/left-to-solve-biology`:

```bash
python3 -I tools/biology_evidence_check.py --author s-d-h --problem eden-fpp-time-constant-z2 \
  evidence/eden-fpp-time-constant-z2/s-d-h-3/run.py \
  evidence/eden-fpp-time-constant-z2/s-d-h-3/claim.json \
  evidence/eden-fpp-time-constant-z2/s-d-h-3/README.md

bash tools/biology_run.sh \
  evidence/eden-fpp-time-constant-z2/s-d-h-3 \
  problems/eden-fpp-time-constant-z2.json
```

### Measured Official Docker Sandbox Replay (`--cpus 1 --memory 2g --network none --read-only`)
Replayed verbatim via `bash tools/biology_run.sh evidence/eden-fpp-time-constant-z2/s-d-h-3 problems/eden-fpp-time-constant-z2.json` inside the pinned image (`python:3.12-slim` + `numpy==2.2.6` + `mpmath==1.3.0`):
- **Lower bound (113/113 blocks):** `19.71 s`, `266` exact `int` contact evaluations, `0` violations.
- **Upper bound (2,486/2,486 blocks):** `~145 s`, `0` violations.
- **Combined official `tools/biology_run.sh` wall time:** `165 s` (exit `0`, well inside the `600 s` limit); peak container memory `~541 MiB` (`26.4%` of the `2 GiB` limit).
- **Official checker verdict:**
  `certified: the run's interval [1863520664353252602576328142718996111826150/4653660349536068961170561156021785991104881, 100000000000000000/244506386786418781] lies inside the claimed [200220957739/500000000000, 102246817879/250000000000] (exact rational comparison)`
  `target established: lower bound 200220957739/500000000000 > 3/10; upper bound 102246817879/250000000000 < 503/1000`
- **Exact JSON output:**
  `{"interval": ["1863520664353252602576328142718996111826150/4653660349536068961170561156021785991104881", "100000000000000000/244506386786418781"]}`

### Positive-Control Mutation Audits
To verify that the exact verifier and screening pipeline fail loudly whenever a claimed bound is strengthened past feasibility (run directly against `run.py` inside the offline Docker container):
- **Lower bound positive control:** perturbing `SHIFT[0]` by $-5 \times 10^{-7}$ (`-5 * 10^15` in integer units) causes `verify_lower` to fail with `ValueError` (`845` exact violations, worst `+4.178e-07` at `((1, 0, 0), 'NN', 815, 195)`).
- **Upper bound positive control:** perturbing `shifts[0]` by $+5 \times 10^{-6}$ (`+5 * 10^11` in integer units) causes `verify_upper` to fail with `ValueError` (`116,314` exact violations, worst `-5.540e-06` at `((0, 8, 8), 'NF', 160, -3, 86)`).

### File Digests (SHA-256)
- `run.py` (`212,951` bytes): `2fb5a9f73b71a3d64bd46992b755a4aeebed45548e71d5e05955303d276327e4`
- `claim.json` (`51` bytes): `a16af8838e986ad454e567770758c5c5217f1532dc8542425595c720bf6bc083`

---

## Acknowledgments & Prior Work

This result builds directly on the foundational comparison-process bounds for 2D exponential FPP developed on Left-to-Solve and in the literature:
- S. E. Alm and R. Parviainen (2002), *Lower and upper bounds for the time constant of first-passage percolation*, Combin. Probab. Comput. 11(5), 433–445.
- S. E. Alm and M. Deijfen (2015), *First passage percolation on $\mathbb{Z}^2$: a simulation study*, J. Stat. Phys. 161, 657–678.
- The open Left-to-Solve comparison verifiers, Lean 4 formalizations, and prior record advances in `s-d-h-1` (`#584`) / `s-d-h-2` (`#735`) and by `@astandrik`, `@lettuceclashroyale-dev`, `@mrcoven94`, `@mettavector`, and `@JustinFleenor`.
