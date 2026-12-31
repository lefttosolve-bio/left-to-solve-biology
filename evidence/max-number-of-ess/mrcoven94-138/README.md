# $\mathrm{TD}(4, 35)$ Asymptotic Certificate for the Maximum ESS Problem ($1.497514497561 \le \gamma \le 2$)

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell = 1.497514497561,\qquad M = 35,\qquad N = 4M = 140,\qquad B = M^2 = 1225,\qquad R = 139,\qquad K = 64,
$$

$$
n = 28KB = 2{,}195{,}200,\qquad m_* = 1 + \lfloor \ell^{1792} \rfloor,\qquad N_* = m_*^B.
$$

The explicit symmetric integer partnership matrix defined in `run.py` has at least $N_*$ distinct strict local maxima (evolutionarily stable strategies) on the simplex $\Delta_{n-1}$. Thus

$$
1.497514497561 < N_*^{1/n} \le \gamma \le 2.
$$

This strictly improves the certified asymptotic lower bound on $\gamma$:
- **$+0.000000041066$ ($+41.066$ parts per $10^{9}$ in absolute terms)** over the parent certificate [#1097 (`mrcoven94-123`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1097) (`1.497514456495`),
- **$+0.000000097517$** over `#996 (mrcoven94-55)` (`1.497514400044`),
- **$+0.000000145835$** over `#952 (mrcoven94-27)` (`1.497514351726`), and
- **$+0.000000993061$** over [#637 (`mrcoven94-8`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637) (`1.497513504500`).

## Credits and Lineage

Builds on: [#1097 (mrcoven94-123)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1097) (`TD(4, 35)`, `1.497514456495`), which is reused verbatim for the matrix construction, `uniform_certificate()`, `cat()`, `count()`, the witnesses and `extra_balance()`; only `certify_td35_lemmas()`, `forest_bonus()` and `main()` are replaced.

The full lineage of records on `max-number-of-ess`: [#1097 (mrcoven94-123)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1097), `#996 (mrcoven94-55)`, `#952 (mrcoven94-27)`, `#736 (mrcoven94-10)`, `#693 (mrcoven94-9)`, [#637 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#627 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#613 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#605 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#592 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#454](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), [#684 (darbybailey-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684), [#445 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445), [#420 (TheBeems-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), `#380` and `#350` by TheBeems, [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272), [#53 (jaykobdetar-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), and `woud420`. The twelve-cell double-adjustment face construction draws on `@brownjasonlee` (desk `#7250` and `#7258`).

Foundational mathematical credit: Haigh (1988, 1989), Vickers–Cannings (1988), Bomze (1992), Broom–Cannings–Vickers (1993) and Bomze–Schachinger–Ullrich (2016, 2018) for the maximum ESS problem and the partnership-game framework; Kirchhoff (1847) for the Matrix-Tree theorem; Austin (1960) and Lewis (1999) for complete-multipartite spanning-tree enumeration; Efron (1965) and Hoggar (1974) for log-concavity; Sylvester, Schur and Sherman–Morrison–Woodbury for determinant-complement and resolvent identities.

## What Changed Relative to #1097

The design, the matrix and the counting framework are unchanged. All gains come from tighter certified bounds in the probabilistic part of the proof (`certify_td35_lemmas()`) and the forest-attachment bonus (`forest_bonus()`). Every new inequality is evaluated in exact integer / `Fraction` arithmetic.

### A. Step 2B: rotated characteristic function

For $L = 12, \dots, 140$ the tilted one-colour characteristic function is certified in the rotated form $F_L(\alpha) = e^{+i c_3 L \alpha^3}\varphi_L(\alpha)$ with $c_3 = 9/2048$. Removing the deterministic cubic phase before certification means the residual phase satisfies $|\arg F_L(\alpha)| \le e_3 L |\alpha|^3$ with $e_3 \in [0.00032, 0.00108]$ (10 tiers), and the additive imaginary slack drops from $2.5\times 10^{-4}$ to $10^{-6}$–$2\times 10^{-6}$ (real slack $10^{-7}$). The certificate checks the real lower envelope $\mathrm{Re}\,F_L \ge e^{-v_L\alpha^2/2 - c_4 L\alpha^4} - 10^{-7}$ and the phase cone on a 128-cell grid with 1024/4096 sub-cells (exact second-order Taylor control with certified 5th-derivative remainders).

### B. Step 3A: the 3D Gaussian core

On $\|t\| \le r_0 = 0.88$ the 3D characteristic function of a forest is $\Psi(t) = \frac{1}{2\pi Z}\int \prod_{a=0}^{3} F(\eta_a(t) + \phi)\,d\phi$ with $\eta_a$ the four tetrahedral projections.
- **Symmetric $\phi$-Jensen.** Restricting to $|\phi| \le \phi_0 = \min(1.5, 5.6/\sqrt{L})$ and pairing $\phi$ with $-\phi$ kills all odd moments of $\phi$ in the exponent.
- **Rotational $t$-Jensen.** Averaging over directions on $S^2$ uses the exact identity $\mathbb{E}_{S^2}[\sum_a \hat\eta_a^4] = 9/20$ (instead of the worst case $7/12$), and $\sum_a \eta_a^3 = 3xyz$ gives $\mathbb{E}_{\mathcal N(0, S^{-1}I_3)}[(3xyz)^2] = 9/S^3$.
- **Rotated phase.** The cubic rotation contributes the exact phase $-3c_3 L\,xyz$ (tracked as `beta3`). The remaining phase obeys $|\Delta_L(t,\phi)| \le a_3|\phi|^3 + a_2 r\phi^2 + a_1 r^2|\phi| + a_0 r^3$ with $a_3 = 4(c_3+e_3)L$, $a_2 = 6e_3L$, $a_1 = 3(c_3+e_3)L$, $a_0 = \frac{\sqrt3}{2}e_3L$. `run.py` asserts that this is $< \pi/2$ for every $L$ (maximum $1.482$ at $L = 12$), so $\mathrm{Re}\,\tilde\Psi \ge 0$ on the core and the cosine loss is at most $\Delta^2/2$. All six cross terms of $\Delta^2$, including $2a_3a_2 r|\phi|^5$, are integrated against exact Gaussian absolute moments.
- **Imaginary part.** Pairing $\pm\phi$ leaves the half-sum of the residual phase plus $\frac12|W_+ - W_-|\cdot|O|$, where $O$ is the odd part of the rotated phase and $|W_+ - W_-| \le W_{\mathrm{env}}\,\delta_{\mathrm{env}}$ is bounded by the gap between the upper and lower modulus envelopes. Both pieces enter `ph_e0` and `ph_e2`.
- **Clean projection.** Additive slacks are handled by projecting each factor onto $\{A \le |w| \le B,\ |\arg w| \le e_3L|\alpha|^3\}$. `run.py` asserts that the summed slacks stay $\le 1/2$.

### C. 3D outer shells and the remainder

The annulus $[0.65, 0.88]$ is split into 4 shells (`r_an = 0.65`, `L_AN_SPLIT = 8`), and there are 12 outer shells up to $2.20$ plus a far-field bound. This yields $R_{\mathrm{hi}}$, `P_max_single` and `P_max_sum`. A separate table `P_max_giant` (valid only when the remainder contains a component of size $\ge 36$) is used only where that condition is known to hold. The certified floor is $R_{\mathrm{lo,min}} = 0.76345$.

### D. Forest bonus theorems

Each forest cell $(j, k, k_1, \mathrm{st})$ receives the maximum of the following lower bounds, each paid against its own cycle penalty:
1. **Determinant penalty cancellation with a $\mathbb{E}[\Delta_a]$ bonus (Theorem R8-1).** In the Sylvester factorisation $\det M_T = (\prod d_a)\det(A_3)(1 - \sum \frac34 uL_a/d_a + \dots)$ the trace penalty is replaced by $\mathrm{pen}_{\mathrm{tr,new}}$ (charged only on trees with $L_a > 10$ when $\psi(10) \ge 0$), and a certified bonus $\mathrm{bon}_{\mathrm{tr}} \ge 0$ uses lower bounds on $\mathbb{E}[\|\delta_a\|^2/L_a - y_{\min}(L_a)\mid\mathrm{bal}]$ (exact 1D and 3D shell distributions for $L \le 16$).
2. **Zero-box direct-difference Master Theorem.** $\det(M_T)\,L^T(\mathbf 1 - M_T^{-1}q) = \det(A)\bigl[(1 - c^TA^{-1}\mathbf 1)|T| - L^TA^{-1}q\bigr]$, used with $P(d)(1 + \mathrm{Tr}_{\mathrm{lo}}(d))$ and the matching old trace penalty, so the two terms are never mixed.
3. **0-hop, 1-hop and 2-hop path decomposition** into the giant component. This uses exact telescoping $X_{ab}Y_b \ge Y_0X_{ab} - uL_aL_bE_{Y,b}$ and the non-negative product lemma $\prod X_r \ge \prod A_r - \sum_r E_r\prod_{s\ne r}A_s$.
4. **$L_{\mathrm{bal}}$ zero box, plus the $B(G)\cap B(L_1)$ box `gm_box`**, with exact joint 1D tails on the giant component and on $L_1$. The joint tail uses monotone prefix/suffix maxima of the exact point-mass bound `pmax1d`, so that $P(X_0 \ge h)$ is bounded correctly.
5. **Per-cell distinct-line 2-cycle bonus** and **2-peel with 2-cycle$(L_1, L_2)$ and the $D_0$ basin** (supermodularity of $\Phi_2(G + D_0) - \Phi_2(G)$).

Singleton counts are bracketed rigorously. Among $k$ trees of total size $s$ with all sizes in $[1, L_2 - 1]$ we have $\max(0, 2k - s) \le k_1 \le \lfloor (k(L_2-1) - s)/(L_2-2)\rfloor$. The upper bound indexes $R_{\mathrm{lo}}$ (non-increasing in $k_1$), the tails (non-decreasing in $k_1$), the bonus coefficient and the $n_{11}$ term. The lower bound indexes the 2-cycle line penalty.

## Matrix Construction and Witnesses

Unchanged from #1097. The $N = 140$ points are partitioned into $P_p = \{35p, \dots, 35p + 34\}$ with $B = 1225$ lines $L_{a,b} = (a,\ 35 + b,\ 70 + (a + b) \bmod 35,\ 105 + (a + 2b) \bmod 35)$. Each group holds $K = 64$ slots of $4\times 7$ grids (`N_DIM = 2,195,200`, `RANK = 785,368`). `run.py` certifies `uniform_certificate()`, runs the complete exact proof in `count(cats)`, exercises the lazy generator `supports(cats)` and verifies the explicit full-rank witnesses in `check_witnesses()`.

## Execution, Independent Audit, and Offline Docker Verification

Run `python3 -I run.py` under Python 3.12. It uses only the standard library (`collections`, `fractions`, `itertools`, `math`, `operator`), with zero float or complex literals and zero `float()` / `complex()` calls. The script rejects `-O` / `-OO` (`if not __debug__: raise SystemExit(1)`, with no output) and prints:

```json
{"interval": ["1.497514497561", "2"]}
```

Verification summary:
- **Final inequality**: a 400-digit `Decimal` evaluation gives $N_*^{1/n}$ root $1.4975144975619658\dots$. The script passes at `1497514497561` and fails at `1497514497562`.
- **Independent audit (`audit_r8.py`, 18/18 checks PASS)**:
  - AST purity, stdlib-only imports, the `__debug__` guard, and size.
  - Exhaustive check of the singleton-count bracket on all 24,131 reachable $(L_2, k, s)$ cells.
  - Exact $36^3$ 3D DFT (written independently in numpy; it reproduces $P_{140}$ to relative error $6\times 10^{-14}$) on 692 random forests covering $j \le 104$, $k \le 22$ and all states: $R_{\mathrm{lo}} \le R_{\mathrm{exact}} \le R_{\mathrm{hi}}$ in every case (minimum slacks $+0.0054$ and $+0.074$). Also `P_max_single[m]` $\ge$ the exact maximum point mass for $m = 8..140$, and `P_max_sum[m]` $\ge$ the maximum point mass of 150 random forests.
  - Phase geometry: $\max|\Delta_L| = 1.482 < \pi/2$.
  - Forest theorem spot checks against exact `numpy` determinants: Theorem R8-1 on 9,556 M-matrices (min margin $+3.35\times 10^{-4}$), the 2-hop bound on 10,000 triples ($+1.87\times 10^{-6}$), and 2-peel $D_0$ supermodularity on 10,000 tuples ($+1.85\times 10^{-5}$).
- **Official offline 1-CPU Docker verification** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):
  - `-O` and `-OO`: both exit `1` with `0 B` stdout and `0 B` stderr.
  - Two bare standalone runs (`timeout -k 5 600 python -I run.py`): both exit `0` (outer wall `138 s` and `120 s`, including container start-up on a shared host), with byte-identical `38 B` stdout equal to `claim.json` and `0 B` stderr.
  - In-container Linux `getrusage` profile: **`84.475 s` total CPU** (`84.370 s` user, `0.105 s` sys), `84.684 s` inner wall, **`298,628 KiB` (`291.63 MiB`) peak RSS**.
- **File integrity**: `run.py` `377,576 B`, SHA-256 `934fc44c6177f3448306ce3cc9b10476f6588f4ef7556ea7afa0733841494c1a`; `claim.json` `38 B`, SHA-256 `24cf45ac09e06fb2000ddda2bccde7d479a4014067a55a9f0eddc5a632e1fc40`.
