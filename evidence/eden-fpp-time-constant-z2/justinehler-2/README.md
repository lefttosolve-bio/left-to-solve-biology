# `eden-fpp-time-constant-z2`: Certified Upper Bound $\mu(e_1) \le 0.408648589149$ (`justinehler-2`)

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

## Summary of Result

We certify that the axial time constant $\mu(e_1) = \lim_{n \to \infty} T(0, n e_1) / n$ of rate-one exponential ($\operatorname{Exp}(1)$) first-passage percolation on $\mathbb{Z}^2$ (equivalently $1/\mu(e_1)$ is the axial asymptotic speed of the 2D Eden / Richardson growth model) satisfies the exact rational enclosure:

$$\frac{3}{10} \;\le\; \mu(e_1) \;\le\; \frac{10^{17}}{244709030338783178} = 50000000000000000/122354515169391589 \;\approx\; 0.408648589149149.$$

- **Strictly self-contained upper-bound contribution:** The lower endpoint `3/10` (`0.30`) is the published rigorous lower bound of Alm & Parviainen (*Combin. Probab. Comput.* 11(5), 2002, 433–445, also listed in `problems/eden-fpp-time-constant-z2.json`). This submission does **not** depend on any unmerged lower-bound PR (such as `#1312` `justinehler-1`).
- **Strict improvement over the live upper-bound frontier:**
  - Certified axial front speed: $v = 244709030338783178 / 10^{17} = 2.447090303387832$, strictly exceeding the prior live frontier $244708886786418781 / 10^{17} = 2.447088867864188$ (originating in `0thomas-5` desk `#18391` and carried verbatim by open PRs `#1277`, `#1285`, `#1298`, and `#1312`) by **$+143552364397 / 10^{17}$ (`+1.435523644e-06`)**.
  - Certified upper bound on $\mu(e_1)$: `50000000000000000/122354515169391589` (`0.408648589149149`), strictly beating the classical benchmark `0.503` (Alm & Parviainen 2002), the merged baseline `0.4785` (`brightburrow-1`), `#1184` (`s-d-h-3`, `0.408987271516`), `#1229` (`mcmorrod-web-1`, `0.408986807129`), and the prior live upper-bound frontier `100000000000000000/244708886786418781` (`0.408648828872650`) by **`-2.397235015e-07`**.

## Lineage and What Changes

This submission builds directly on the retained-site drift framework for the 11-mask comparison process introduced and refined across:
- `s-d-h-2` (`#735`) and `s-d-h-3` (`#1184`),
- Anton Standrik with Codex (edition 6, Sections 9–14),
- `0thomas-5` (desk `#18391`), independently audited on the desk in notes `#20560` and `#20566`, and carried unchanged in `#1277` (`tanaeem-moosa-1`), `#1285` (`tanaeem-moosa-2`), `#1298` (`mcmorrod-web-2`), and `#1312` (`justinehler-1`).

Within the **exact same 11-mask dynamics, message space, U5 large-gap reduction ($h_t - h_r \ge 19$), U5a four-row connectivity filter ($3{,}900{,}739{,}005{,}715$ eligible pairs across $2{,}601$ disjoint rectangles), and U7 one-sided IEEE-754 Higham rounding error proof**, we strictly strengthen the certified speed $v$ by:

1. **Expanded `FY` flux-pair basis (`345` pairs vs `165` in `#1277`/`#1298`):** Extends auxiliary channel support across levels `0..6` inside `[-4, 8]` while preserving the exact high-slide scalar guard `i // 3 <= 4 or i % 3 or j % 3` and the U5 window `[-4, 8]`.
2. **Expanded `FZ` raw-flux pair basis (`153` pairs vs `66` in `#1277`/`#1298`):** Extends auxiliary channels across levels `1..6` inside `[1, 6] \subset [-11, 15]`, keeping all coordinates strictly inside the U5 large-gap window.
3. **Refined low-end `SKEW` bin partition (`CUTS = [-11, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9]`, `HIGH = 9`, `16` bins vs `14` in `#1277`/`#1298`):** Splits the lower tail `[-11, -3)` with additional cutpoints `-5` and `-4` while retaining `HIGH = 9`.
4. **Preserved `W30` message & row operators (`auxLevels = [2, 3]`, `14x14` `sites`, `steps`, `bias`, `RAW_SPECS`):** Keeps the exact same 828-law `14x14` row operators and `W_DIM = 30` exterior dot compression verbatim from `#1277`/`#1285`/`#1298`, re-optimizing all `498` skew flux pairs per mask, `16`-bin skew matrices, shifts, and rim gauges via row-normalized proximal augmented Lagrangian cutting planes (`0` violations across all `3,900,739,005,715` eligible pairs).

All numerical discovery (row-normalized proximal augmented Lagrangian cutting-plane optimization) is completely outside `run.py`. Only the rounded exact integer certificate (`107598` bytes total for `run.py`, zero floating-point literals) is embedded in `run.py`, and `run.py` verifies every structural, positivity, symmetry, divisibility, and contact-sign inequality from scratch.

---

## Proof Outline (Sections U1–U7)

### U1. Retained-site records and drift criterion

A record is a finite sequence of consecutive nonempty rows spanning row zero, where each row $r = (h_r, u_r)$ retains its leader $h_r$ and sites $h_r - j$ ($1 \le j \le 4$) whose vacancy bit $j-1$ is clear in the 11-mask list
$$\texttt{MASK} = (8, 9, 10, 11, 12, 13, 14, 15, 0, 4, 6).$$
Let $J_r$ denote the retained lags of row $r$ (always including $0$). Starting from the single-row seed $(0, 0)$ retaining $\{-3, -2, -1, 0\}$, only records reachable by a finite sequence of unit-rate nearest-neighbour insertions (`transform`) are considered. Each arrow destination is inserted into its target row, sites at lag $> 4$ behind the new leader are dropped, and lag $4$ is dropped if the resulting mask is not in `MASK` (setting bit $3$). Birth into an adjacent empty row creates a singleton. Thus every successor source set is a subset of the enlarged source set.

For any finite nonempty source set $A \subset \mathbb{Z}^2$ and fixed target $z \in \mathbb{Z}^2$, let $H(A) = \mathbb{E} T(A, z)$. By the minimum-of-exponentials and memorylessness identity on finite boxes (passing to $\mathbb{Z}^2$ by monotone convergence dominated by a fixed path),
$$b H(A) = 1 + \sum_{e\text{ leaving }A} H(A \cup \{\text{dest}(e)\})$$
whenever $z \notin A$ (where $b$ counts leaving edges). By monotonicity of $H$ in $A$, the generator $\mathcal{L}$ satisfies $\mathcal{L} H \ge -1$ on all reachable records, including under translations and vertical reflections.

Let $X = \max_r h_r$ and $w$ be the number of rows. Since $\mathcal{L} w \le 10$ (at most 5 retained sites per end row) and there are at most $20w$ arrows, any record potential $F$ satisfying
$$\mathcal{L} F \ge v > 0, \qquad F \le X + C_b + \frac{b}{2} w \quad (\forall b > 0)$$
implies $\mu(e_1) v \le 1$: for $0 < b < v/11$, $q = v - 11b$, integer $n \ge 1$, and $N \ge 2qn/b$, the function $\Phi = F - bw + qH$ on $0 \le X \le n$, $w \le N$ cannot attain a supremum above $n + C_b + qz$ (where $H \le z + n - X$), because any record above that threshold satisfies $bw/2 < (q-1)(n-X) \le qn \implies X < n, w < N$, so all successors remain in the region and $\mathcal{L}\Phi \ge v - 10b - q = b > 0$, contradicting a record within $b/(20N)$ of the supremum. Averaging reflections $(x, j) \mapsto (a + x, d \pm j)$ against $Q_k(d) = (d^2 + kN^2 + \rho^2)/(2\rho)$ and letting $k \to \infty$, $n \to \infty$, $b \downarrow 0$ yields $\mu(e_1) \le 1/v$.

### U2. Three-channel messages and potential $F$

With exact integer scales $A = 10^{12}$, $D = 10^{16}$, $B = 10^{17}$, signals at each level $x \in \mathbb{Z}$ have three channels $(0, 1, 2)$ (scalar plus two auxiliary channels) with combined index $3x + c$. Let $e = (1, 0, 0)$, $\Pi$ be scalar projection, and $s_x(t) = e\,\mathbf{1}_{t \ge x}$. With $\ell = (1, -1, 0)$, $m = (1, 1, -2)$ and $\beta_j = \texttt{bias}[j]/A$, an atom at $(x, i)$ is $s_x$ plus auxiliary entries $\ell_i - \beta_1, m_i - \beta_2$ at level $x$. Ordinary messages are finite probability mixtures of atoms, reconstructed level-by-level by
$$p_i = \frac{d}{3} + \frac{\ell_i (y + \beta_1 d)}{2} + \frac{m_i (z + \beta_2 d)}{6}.$$

The symmetric half-width-7 convolution $P = \texttt{steps}/D$ has centred nonnegative scalar-to-scalar weights summing to $1$ and zero auxiliary taps at lags $\pm 7$. Each row operator $G_r = K_r P$ uses the symmetric `14 x 14` integer block `sites[u]/B` on `SITE = support(-3, 6, [2, 3])` and acts as $\Pi$ above level 6 (zero below $-3$). `run.py` verifies in exact Python integer arithmetic that all $828$ projected output laws `LAWS` have nonnegative integer entries summing to $M = 6 B A^2 D = 6 \cdot 10^{57}$.

For a record of rows $1, \dots, w$, set $f = G_1 \cdots G_w e$ and $F = \langle Pe, s_0 - f \rangle$. Above $X + 6$ all auxiliary outputs vanish, so scalar jumps above $X + 14$ undergo centred increments in $[-7, 7]$; Cauchy–Schwarz and AM-GM give $F \le X + 14 + C_0 + 7\sqrt{w} \le X + 14 + C_0 + 49/(2b) + bw/2$, establishing the growth hypothesis of U1.

### U3–U4. Local contacts, cut current, and telescoping speed

For exterior messages $a, b$ and row update $\Delta_r(x) = K_r - K_{r'}$, transposition gives the price increment $\langle Pa, \Delta_r(x) Pb \rangle$. Let $H_r = \sum_{j \in J_r} (\Delta_r(h_r - j - 1) + \Delta_r(h_r - j + 1))$ and $D_{rt} = \sum_{j \in J_t} \Delta_r(h_t - j)$. With cut current
$$J(a, b) = \sum_{k=1}^{8} c_k \langle Pa, U_k b \rangle + \sum_{k=1}^{4} w_k \langle Pa, \Pi U_k P b \rangle + \langle a, V b \rangle,$$
where $U_k f(x) = f(x+k) - f(x-k)$ and $V$ is a translation-invariant skew operator on auxiliary channels $(1, 2)$ with shift range $|d| \le 12$, the row difference $\nabla_r J(a, b) = J(a, G_r b) - J(G_r a, b)$ decomposes into symmetric operators $N_r + B_r$ (windows $[-11, 14]$ and $[-14, 17]$) plus $-\langle a, V G_r b \rangle - \langle b, V G_r a \rangle$.

Each row $r = (h_r, u)$ carries three skew-symmetric local cost-transfer forms (all cancelling identically when summed across adjacent cuts):
1. $4 \langle Pa, Y_r Pb \rangle$, with $Y_r^\top = -Y_r$ supported on `FY` (345 pairs inside levels $[-4, 8]$);
2. $4 \langle a, Z_r b \rangle$, with $Z_r^\top = -Z_r$ supported on `FZ` (153 pairs inside levels $[1, 6] \subset [-11, 15]$);
3. $S_r(a, b) = p_r(a)^\top L_u p_r(b)$, with $L_u^\top = -L_u$ acting on scalar bin masses defined by `CUTS = [-11, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9]` (`HIGH = 9`).

Defining $E_r(a, b) = 2 \langle Pa, H_r Pb \rangle + 4 \langle Pa, Y_r Pb \rangle + 4 \langle a, Z_r b \rangle + S_r(a, b) - \nabla_r J(a, b)$, $L_{rt}(a, b) = E_r(a, G_t b) + 4 \langle Pa, D_{rt} P G_t b \rangle$, and $C_{rt}(a, b) = L_{rt}(a, b) + L_{tr}(b, a)$, summing over all internal cuts and both virtual ends (gap $40$) telescopes to
$$\sum_{\text{all cuts}} C = 4(\mathcal{L} F - v), \qquad v = \sum_{k=1}^{8} k c_k + \sum_{k=1}^{4} k w_k = \frac{244709030338783178}{10^{17}}.$$

### U5 & U5a. Finite reduction and four-row connectivity

For $h_t - h_r \ge 19$:
- $K_t P K_r = K_t P \Pi$ and $K_r P G_t b = \Pi P G_t b$ (since $P G_t b = 0$ on levels $\le h_r + 8$ and $G_r a = \Pi Pa$ on levels $\ge h_r + 7$).
- At the low row $r$: $P G_t b = 0$ on all levels $\le h_r + 8$ (covering every coordinate of `FY`), $G_t b = 0$ on all levels $\le h_r + 15$ (covering every coordinate of `FZ` and all bins of $S_r$), and $V G_r G_t b = V \Pi P G_t b = 0$.
- At the high row $t$: $P G_r a = P \Pi P a$ on all levels $\ge h_t - 4$ (covering `FY`), $G_r a = \Pi P a$ on all levels $\ge h_t - 11$ (covering `FZ` and $S_t$), and the combined current commutators depend only on $K_t P K_r = K_t P \Pi$.
- Since $K_r$ has nonzero auxiliary rows only at levels `{2, 3}` and $V$ shifts by $|d| \le 12$, $R = -V K_r$ acts only on rows in `[-10, 15] \subset [-14, 17]`, completely inside the raw read window $[-14, H + 17]$ and working window `JJ = [-14, 26]`.

Thus every gap $> 20$ reduces to gap $20$ (2,486 central triples $(d, u, v)$). Applying the exact four-row historical connectivity condition (U5a) and the 47 distinguished scalar codes (`distinguish`, verified for exact divisibility by $6A$) partitions the reachable exterior pairs into $2{,}601$ disjoint rectangles totalling $3{,}900{,}739{,}005{,}715$ eligible pairs.

### U6–U7. Exact integer scaling and Higham IEEE-754 error analysis

All operator, law, and bin-endpoint tables are built in exact arbitrary-precision Python `int` arithmetic at common scale $A^2 B^3 D^4 = 10^{139}$, and every value passed to `nearest()` is verified to be a Python `int` with magnitude $\le 10^{95}$. Subsequent binary64 screening uses strict one-sided Higham bounds (assuming IEEE-754 binary64, unit roundoff $u = 2^{-53}$, `np.seterr(all="raise")`, checked `nmant == 52`):
1. **Raw contact sheet:** Both $Z$ and the absolute-monomial bound $T \ge |Z|$ are computed over inner dot length $\le 123$, bin count $\le 27$, and $\le 15$ arrows ($< 600$ rounding factors, $\gamma = 600u/(1 - 600u)$). Deducting $2^{-42} \widehat{T}$ gives a certified lower bound on $Z$, verified finite and $\le 10^{149}$.
2. **Compressed exterior averaging (`W_DIM = 30`):** Before each length-30 exterior dot (24 factored scalar levels plus 6 auxiliary weights at levels `2, 3`), deducting $2^{-44}|z_j|$ covers the $\le 160$-factor Higham error $\gamma' = 160u/(1 - 160u) < 2^{-44}/(1 + 2^{-44})$ for both signs.
3. **Exhaustive branch-and-bound (`validate_sheet`):** Every one of the $2{,}601$ rectangles is certified to have nonnegative lower-bounded value on all $3{,}900{,}739{,}005{,}715$ eligible pairs. All runtime checks use explicit `_req(...)` guards, and `run.py` explicitly aborts if invoked with `python -O`.

## Verification

- `python3 -I tools/biology_evidence_check.py --author justinehler --problem eden-fpp-time-constant-z2 evidence/eden-fpp-time-constant-z2/justinehler-2/*`: `OK: ready for its check` (exit `0`).
- `bash tools/biology_run.sh evidence/eden-fpp-time-constant-z2/justinehler-2 problems/eden-fpp-time-constant-z2.json` in `lts-biology-run:ba0c7bb96b07` (1 CPU, 2 GB RAM, no network): exit `0`, `certified`, `target established` in 61 s.
- `python3 -O evidence/eden-fpp-time-constant-z2/justinehler-2/run.py`: rejected with exit status `1` (`RuntimeError`).
- AST audit: `0` floating-point literals in `run.py`; `0` forbidden imports.
