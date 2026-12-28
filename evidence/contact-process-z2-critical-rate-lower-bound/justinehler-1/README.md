# Contact Process on $\mathbb{Z}^2$: Exact Certified Lower Bound `398979/1000000` (`0.398979`)

This contribution certifies a new rigorous lower bound for the critical infection rate of the nearest-neighbor contact process on $\mathbb{Z}^2$ (unit recovery rate, infection rate $\lambda$ per occupied nearest neighbor):

$$\lambda_c(\mathbb{Z}^2) \ge \frac{398979}{1000000} = 0.398979$$

This strictly improves upon:
- Open PR `#1297` (`mcmorrod-web-4`, `19937/50000 = 0.398740`) by **`+239/1000000` (`+0.000239`)**
- Open PR `#1287` (`tanaeem-moosa-2`, `199369/500000 = 0.398738`) by **`+241/1000000` (`+0.000241`)**
- Desk candidate `jbasdekis7-3` (`15959/40000 = 0.398975`, note `#20482`) by **`+1/250000` (`+0.000004`)**
- Published literature baseline `0.362` (Cho 2025, arXiv:2505.13609) by **`+36979/1000000` (`+0.036979`)**

The upper endpoint `"1"` is conservative (classically $\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z})/2 \le 1$) and is not a new upper bound; the machine-readable target of `problems/contact-process-z2-critical-rate-lower-bound.json` is the lower bound (`beat.lower = 0.362`).

## Provenance and Credits

This exact certificate builds on the invariant-measure linear-programming bootstrap of Cho (2025, §2.4, arXiv:2505.13609) and the `3,214,445`-shape `[-1, 12]^2` family, sparse representation, compressed hint encoding, and two-limb exact integer verification framework developed across prior contributions:
- **`jbasdekis7-3`** (`15959/40000`, desk note `#20482`) — coupled tridiagonal comparisons, backward predecessor recursion on boundary vacancies, direct activation terms, two-site recovery pairs, single-vacancy resolvents, polynomial warm-start, and the 2-star pair bound `PAIR423`
- **`mcmorrod-web-4`** (PR `#1297`, `19937/50000`) and **`tanaeem-moosa-2`** (PR `#1287`, `199369/500000`) — 3-hit and 4-hit stationarity cuts, `widen`/`widen_multi`, raw LZMA1 hint packing, and two-limb exact integer accumulation
- Earlier lineage: `mcmorrod-web-3` (`#1260`), `tanaeem-moosa-1` (`#1236`), `mcmorrod-web-2` (`#1230`), `mcmorrod-web-1` (`#1227`), `CaseyRDolan-1` (`#1176`), `Smart-turtle` (`#1093`), `mrcoven94` (`#639`, `#603`, `#577`, `#474`), and merged `SpicyTrading-1` / `andreasfp96-stack-1`.

No previous lower bound is assumed as a premise: `run.py` constructs and checks every inequality from scratch in exact integer and `fractions.Fraction` arithmetic.

## New Mathematical Strengthening

Every new bound below is checked in exact integer / `fractions.Fraction` arithmetic inside `run.py` with assertions enabled (`if not __debug__: raise SystemExit(1)`).

### 1. Hinge-Quadratic Vacancy Drift Test & Extended Predecessor Recursion (`FLOW_DEPTH = 8`, `FLOW_LIMIT = 56`)
In the backward recursion bounding the conditional mean boundary vacancy count $E[D \mid E]$ for an event $E$ with $\le r$ hit groups, total marked sites $\le r + h$ ($h \in \{0, 1\}$), exact vacancy boundary $d = d(W)$, $m$ selected exterior incidences, and at least $u$ contacts from $W$ to marks:
- We replace the symmetric quadratic test $(y - b') + \theta(y - b')^2$ (whose slope at zero shrank to $1 + \theta(1 - 2b') < 1$ and required $2\theta b' < 1$) with the **hinge-quadratic test**
  $$f(y) = (y - b') + \theta (y - b')_+^2 \qquad (\theta \ge 0).$$
  This is strictly increasing and discretely convex for every $\theta \ge 0$, satisfies $f(y) = y - b' \le 0$ for $y \le b'$ and $f(y) \ge y - b'$ everywhere, and preserves the full minimum increment $\Delta = f(1) - f(0) \ge 1$ (eliminating slope shrinkage in both the entry-shift budget $\delta$ and the drift bonus $T L_0$). We test two exact rational curvatures $\theta \in \{\tfrac{1}{2}, 1\} \cdot \lambda / (A + 2(1 + 3\lambda))$ and verify the pointwise lower supporting line $\Psi(y) \ge s(x - y)$ for all integers $0 \le y \le m$ in exact integer arithmetic.
- We replace elementary depth-0 single- and pair-vacancy factors in `base`, discarded recovery edges, `entry_shift`, and `bonus` with exact tridiagonal resolvent bounds `vac1` ($a_s = y/(1+y)$) and two-site adjacent-vacancy resolvent bounds `vac2` ($c_s^{-1} = y/(1+2y)$ for $E_{F,z,y}$, using $d(W \cup \{z, y\}) \le d + 4 - 2(k_z + k_y)$ and noting that both $z$ and $y$ are vacant post-entry on both recovery transitions). When activation entries $A_i$ are retained simultaneously in the same resolvent balance for $H_z$, $H_v$, or $H_{zv}$, the post-entry activation mean $x_{\text{act}} = (m'-3)_+ / (r+2+\lambda(d'+6+4h))$ enters with exact denominator $1 + y_{\text{rec}}$ (using exact rational $1/(1+y_{\text{rec}})$ from `vac1_mu` when recursive vacancy factors are active, exact $1/(1+y_1)$ otherwise, and exact `ic0` on the recovery transitions from $H_z, H_v$ into $H_{zv}$ while `ic0a` weights the direct activation transition into $H_{zv}$).
- We extend the recursion to all boundary sizes $4 \le d \le 56$ (`FLOW_LIMIT = 56`, covering every shape through size 14) and to depth 8 for $d \ge 32$ (depth 7 for $26 \le d \le 30$, depth 6 for $d \le 24$). All conditioned sites stay within distance 9 of $[0, 11]^2$, so the finite LP window $[-9, 20]^2$ suffices.

### 2. Unified Coupled-Tail Comparison $(u, v)$ with Exact Supporting Line
To unify the coupled geometric-return test ($v > 0$, constant $c$) and the uncoupled resolvent + Jensen test ($v = 0$, $c(j) = u(j)$), we use the exact test function $F = \mathbf{1}_E u(D) + \sum_{t \ge 1} (2h)^{t-1} v(D)$ with $h = (r + 2 + \lambda(d+10))^{-1}$ and nonnegative, nondecreasing, discretely convex $u, v$ satisfying $0 = v(0) \le v(j) \le u(j)$, $(q_0 - Q_3)u - \lambda(d-j)v = 1$, and $(q_2 - Q_3)v \le v/h$. On one-occupied-site states $J_w$, $L F \ge c(D) := u(D) - P_{2h}v(D)$. Choosing exact rationals $\alpha > 0, \beta \ge 0$ verified pointwise via
$$c(j) \ge \alpha + \beta (j - \mu_R) \qquad \forall j \in \{0, 1, \dots, m\}$$
implies $E[L F \mid J_w] \ge \alpha$ without requiring $c$ itself to be convex or constant. By activating $v(j) > 0$ only in the tail $j > k_0 \approx \lfloor \mu_R \rfloor$ (for $4 \le m$ and $d \le 48$), we retain geometric returns on high-$D$ states while keeping $P_{2h}v \le 0$ for $j \le k_0$, strictly reducing $K$ over both pure resolvent and pure coupled comparisons (verified in exact integer tridiagonal arithmetic). For each parameter tuple, `cross_scalar` evaluates the Pareto-undominated valid pairs $(K, F)$ and selects the tightest valid bound.

### 3. Third-Difference Jensen Pair-Vacancy Gain & Recursive Single-Vacancy Factors
- For every resolvent $g$ (and whenever $\Delta^3 u \ge 0$ is verified in exact integers), the backward increment $\Delta^- g(j) = g(j) - g(j-1)$ ($1 \le j \le m$) is nondecreasing and discretely convex. On $\{E, z \text{ vac}\}$ and $\{E, z, y \text{ vac}\}$, $D \ge 1$ (from $z$) plus the remaining $m-1$ boundary incidences, giving $E[D \mid E, z, y \text{ vac}] \ge \mu_{zy} = 1 + (m-1)\,\text{vac1}(r, d+6, \max(0, m-2))$. By Jensen, we replace the constant slope $g(1)-g(0)$ in the joint-vacancy drift gain (and activation drift gain) by $\widehat{\Delta^- g}(\mu_{zy})$.
- For two-singleton rows (`row == 0`), we strengthen the four elimination factors $a_0, a_1, b_0, b_1$ by replacing the depth-0 entry mean inside `vac1_mu` with exact recursive post-entry lower bounds over all $(v_z, t, v_w, v_{wz})$ configurations of $E \cap \{z=1\}$, $\{J_w, z \text{ vac}\}$, and $J_w \cap \{z=1\}$.

### 4. Second-Comparison Pair-Vacancy Gain
On one-occupied-site states $J_w$ ($w \in N$) for two-singleton rows, vacant exterior endpoints not incident to $w$ still have activation rate strictly below $3\lambda$, adding a pair-vacancy drift gain $\kappa_1 = \lambda \Delta^- g \cdot (2m + d - 24)_+ \cdot L_1$ (with $L_1 = (a_1 + b_1)\,\text{vac2}(3, d+8, m-1)$ and `assert a1 >= 2*L1`) to the generator of the second comparison $G$ (both geometric and one-site active tests, with 3rd-difference Jensen $\mu_{zy,1} = 1 + (m-1)\,\text{vac1}(3, d+10, (m-2)_+)$ on the one-site active resolvent). Subtracting the $w$-independent constant $\kappa_1$ from $T_0$ preserves the argmax load ordering and strengthens $b'_B, b'_C$.

### 5. Non-Singleton Two-Group (`|J| = 2, 3`), Triple (`r = 3`), and Quadruple (`r = 4`) Upgrades
- **Two-site group backward recursion (`|I|=1, |J|=2`, $h = 1$):** We extend the predecessor recursion to $h = 1$ using $u_{\text{act}} = \max(0, u - 4h)$ for boundary contacts to occupied marks, exact exit-rate uncertainty $C = h + \lambda(d - m - u_{\text{act}})$ (rigorously accounting for both the $-1$ recovery exit drop when both sites of $J$ are occupied and up to $4h$ contacts to a vacant site of $J$), branching activation into $J$ onto the $h = 0$ recursion, `vac1` single-vacancy factors, and `pair_gain_vac` ($T = (2m+d-12)_+$ for $|J|=2$ and $(2m+d-16)_+$ for $|J|=3$, invariant to internal edges of $J$).
- **Expanded direct activation arrows:** We add exact direct activation arrows into the singleton mark $I$ (`side = 0`) for $|J| = 2$ and $|J| = 3$ ($k \le 13$), and extend direct arrows into $|J| = 2, 3$ through layer $k = 14$, using the conservative predecessor boundary shift $d + 2 + 4|J|$ (`d+10` for $|J|=2$, `d+14` for $|J|=3$).
- **Triple (`r = 3`) and quadruple (`r = 4`) stationarity:** We compute exact usable-site boundary $d_V = \sum_{w \in V}(4 + d(W) - d(W \setminus \{w\}))/2$ directly from the existing `mat[4]` / `mat[15]` rows, and apply `vac1` inactive-arrow subtraction, `SECOND_POT` entry/exit weights, `pair_gain_vac`, and all-singleton backward/coupled-tail bounds (`BACKWARD_R`).

## Exact Certification Summary

- **Finite LP window:** `[-9, 20]^2`
- **Certified rate:** `398979/1000000` (`0.398979`)
- **Nonempty cylinder rows:** `3,214,445` (`3,214,446` including the empty row)
- **Deletions / directed boundary arrows / exterior columns:** `30,417,875` / `83,557,626` / `17,781,955`
- **Available ordinary two-group cuts:** `25,491,750`
- **Exterior column group breakdown:** `296` (1-group), `17,516,597` (2-group), `233,032` (3-group), `32,030` (4-group)
- **Backward / coupled-tail table entries:** `234` two-singleton (`185` strict CoupledTail $K$-wins), `348` `$h=1$` two-site-group (`231` strict CoupledTail $K$-wins), `736` `$r \in \{3, 4\}$` all-singleton (`543` strict CoupledTail $K$-wins)
- **Exact two-limb integer verifier (`DEN = 2^18`, `H_SHIFT = 47`, `BASE_ADJ = 2^20`):**
  - `max bound`: `55,415,136,241,483,416` (`< 2^63`, overflow-free)
  - `mass`: `903,771,787,327,824`
  - `sign charge`: `2,836,652,498`
  - `charge with two specified hits`: `2,726,660,193` (after `PAIR423` 577/1000 discount: `1,263,369,567`)
  - Exact Python `int` objective check `assert upper < 0`: **passed**
  - Final output JSON: `{"interval": ["398979/1000000", "1"]}`

## Verification Receipt

- **Official sandbox (`tools/biology_run.sh` with `lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only`, `600 s` limit):**
  - `run: exit 0 after 511 s (docker sandbox)` (`89 s` headroom under `600 s`)
  - `certified: the run's interval [398979/1000000, 1] lies inside the claimed [398979/1000000, 1] (exact rational comparison)`
  - `target established: lower bound 398979/1000000 > 181/500`
  - Peak RSS inside container: `1973.9 MiB` (`rss_after_build_mb = 1967.7`, `rss_after_search_mb = 1973.9`, strictly `< 2 GiB`)
- **Format & title checks:**
  - `tools/biology_evidence_check.py --author justinehler --problem contact-process-z2-critical-rate-lower-bound`: `OK: ready for its check` (exit `0`)
  - `tools/biology_title.py --title "Biology result: contact-process-z2-critical-rate-lower-bound" --problems problems`: `contact-process-z2-critical-rate-lower-bound` (exit `0`, zero warnings)
- **Assertion & sandbox-safety checks:**
  - `python -O -I run.py` (Docker and host) and `python3 -OO -I run.py` (host): rejected immediately with exit `1`
  - AST import audit: Python 3.12 stdlib + `numpy` only (`base64`, `fractions`, `functools`, `gc`, `hashlib`, `itertools`, `json`, `lzma`, `math`, `numpy`, `os`, `resource`, `struct`, `sys`, `time`, `zlib`)
- **Independent red-team proof audits (all passed, 0 failures):**
  - Exact `Fraction` re-verification of `PAIR423`, `vac1`/`vac2`/`vac1_act`/`vac2_act`/`vac1_mu`, hinge-quadratic true-rate bounds for $h \in \{0, 1\}$ (including $-1$ recovery exit drop when both sites of $J$ are occupied), `coupled_states` ($r \in \{2,3,4\}$), `cross_scalar` (1,440 tuples), `trifour_scalar` (96 tuples), and `CoupledTail` multi-site generator inequalities ($t = 0\dots 5$, 959 certificates).
  - Exhaustive lattice-geometry verification across 15,000 random shapes each for $m_{\text{code}}$, $d_V$, $T = (2m+d-4(r+h))_+$, $\kappa_1$ ($2m+d-24$ on $J_w$), `rec_vac_pair(s)` parameter coverage, and $h=1$ predecessor transitions.
- **File sizes & SHA-256 checksums:**
  - `run.py` (`484,862 B < 500,000 B`): `9427bde654e1365eece6094398083546ecb33ed04ade8a541a00829683c7f23b`
  - `claim.json` (`38 B`): `3d3ae08347530b3be7cec7dc4f76fdcc77abaf0100c28940314027d560eda7cb`
