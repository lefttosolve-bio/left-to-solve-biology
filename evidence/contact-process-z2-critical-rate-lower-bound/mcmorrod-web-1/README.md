# Refined two-hit stationarity lower bound for the square-lattice contact process

For the [Left to Solve problem](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound), with site recovery rate $1$ and infection rate $\lambda$ per occupied nearest neighbor on $\mathbb{Z}^2$, this submission certifies the rigorous enclosure

$$
\boxed{\,\frac{3189}{8000} \le \lambda_c(\mathbb{Z}^2) \le 1\,}.
$$

The lower endpoint is **0.398625**, improving on [PR #1176 (`CaseyRDolan-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1176)'s `797169/2000000` (**0.3985845**) by **+0.0000405** (and on the published baseline `0.362` by **+0.036625**). The upper endpoint `1` follows from the standard one-dimensional upper bound.

## Attribution and provenance

This submission builds directly on **`CaseyRDolan-1` (PR #1176)**, keeping the exact same `[-1, 12]^2` window, 3,214,445 nonempty set family, packed deletion-hint table, BiCGStab proposal generator, and exact arbitrary-precision integer verification pipeline, and upstream work credited there (`Smart-turtle` #1093, `mrcoven94` #639/#603/#577/#474/#415, `mv2sa` #408, `TheBeems` #369, `woud420` #330, #235, #108, and Cho's invariant-measure bootstrap `arXiv:2505.13609`).

## Exact changes over PR #1176

Only two mathematical tightenings (plus a search stopping tolerance tweak that does not enter the proof) are applied over PR #1176:

1. **Exact fine-grained two-hit relaxation factor (`DEN = 4096`) at the exact claimed rate $\lambda = p/q$:**
   From stationarity of the two-hit event $H(W)$ ($x, y$ occupied, $W = X \setminus \{x, y\}$ empty) with $|L| = n$ valid single-site relaxations $w \in L \subseteq W$,
   $$
   G = \sum_{w \in L} H(W \setminus \{w\}) \le \bigl(n + 2 + \lambda\,d(W)\bigr)\,H(W).
   $$
   Because $d(W) \ge 0$, for every $\lambda \le p/q = \text{CLAIM} = 3189/8000$ this gives
   $$
   G \le \frac{q(n+2) + p\,d(W)}{q}\,H(W).
   $$
   PR #1176 used the coarse factor $c = m/256$ with $m = \lfloor 1280 / (10 + 2d(W) + 5n)\rfloor$ (hardcoded at $\lambda < 2/5$). Here we set `DEN = 4096` and compute in exact integer arithmetic
   $$
   m = \left\lfloor \frac{\text{DEN}\cdot q}{q(n+2) + p\,d(W)} \right\rfloor, \qquad c = \frac{m}{\text{DEN}},
   $$
   explicitly asserting `0 <= coeff` and `coeff * (q*(n+2) + p*d(W)) <= DEN * q` for every term. This preserves the exact identity $v(X) = [T(X) - cG] - [H(W) - cG]$ with $0 \le H(W) - cG \le 1$, eliminating rounding loss from the `1/256` grid and tightening $\lambda < 2/5$ to $\lambda \le 3189/8000$.

2. **Relaxed internal-edge filter in `beyond()` (`edges >= k - 2`):**
   PR #1176 restricted two-hit relaxation eligibility to unmodified two-singleton columns with `edges >= k - 1` (yielding 5,452,880 available cuts). The stationarity inequality $G \le (n + 2 + \lambda d(W)) H(W)$ holds regardless of the internal edge count of $X$, provided $X$ uses its unmodified two-singleton decomposition (`parts[:, p] == [X\{i}, X\{j}, X\{i,j}]`, asserted verbatim) and every expansion term $X \setminus \{w\}, W \setminus \{w\}, W \setminus \{w\} \cup \{x\}, W \setminus \{w\} \cup \{y\}$ lies in the family (asserted verbatim). Relaxing `edges >= k - 1` to `edges >= k - 2` expands the verified relaxation pool from **5,452,880** to **10,127,742** cuts.

3. **Scaling and proposal convergence:**
   To accommodate `DEN = 4096` cleanly inside signed 64-bit integer accumulation bounds, the rounded proposal multiplier vector $h$ is scaled by $2^{44}$ (instead of $2^{49}$); every `int64` overflow assertion (`DEN * max|w| < 2^63` and per-level `bound < 2^63`) is enforced unchanged (`max bound = 1,734,579,155,058,545,640 < 2^63`). In the floating-point BiCGStab hint generator (which is untrusted and verified completely by `verify()`), the early-exit residual tolerance is set to `norm < 1e-6` (exiting at half-iteration 112 instead of ~124) to keep Docker wall time comfortably under 600 s.

## Verification and measured results

### Local run (exact integer witness)
- **Window / set family:** `[-1, 12]^2`, `3,214,445` nonempty rows, `30,417,875` deletions, `83,557,626` arrows, `17,781,955` exterior columns (`13,644` one-group, `17,665,466` two-group, `102,811` three-group, `34` four-group).
- **Available two-hit relaxations:** `10,127,742` (vs. `5,452,880` in PR #1176).
- **Overflow guard:** `max bound = 1734579155058545640 < 9223372036854775808` (`> 5.3x` headroom).
- **Exact dual check:** `mass = 290571551355191`, `sign charge = 2092747`,
  $$
  U = -228714535895393243 < 0.
  $$
  This contradicts stationarity at $\lambda = 3189/8000$ with $\rho > 0$; by domination and monotonicity of the contact process, $\lambda_c(\mathbb{Z}^2) \ge 3189/8000 = 0.398625$.
- **Peak RSS:** `1715.0 MiB` (`< 2048 MiB`).

### Official Docker sandbox check (`tools/biology_run.sh`)
Run in the pinned container (`--network none --cpus 1 --memory 2g --read-only`):
```
run: exit 0 after 517 s (docker sandbox)
certified: the run's interval [3189/8000, 1] lies inside the claimed [3189/8000, 1] (exact rational comparison)
target established: lower bound 3189/8000 > 181/500
```

### Positive-control check
Raising `CLAIM` by `+0.000010` to `79727/200000` (`0.398635`) with the identical code path fails loudly as expected (`sign charge = 3833352`, `upper = +4110676443600229624 > 0`, `AssertionError` on `assert upper < 0`).

### File digests (SHA-256)
- `run.py` (`497,149` bytes): `136a28e23948c5b510d11d3a67767382b5927e92e08cc50544e7b5bb74f14ad4` *(only the top module docstring attribution was updated after the 517 s Docker run above; all executable code after the docstring is byte-for-byte identical to the tested binary with SHA-256 `71e33ef3012280a108c3a041f1c892909551fb225bc0685b1d69c2690a53e30d`)*
- `claim.json` (`33` bytes): `1f78e02f00ba5cb2de5a991f4915859659b8da30e62f86557e5ba645dab5051f`
