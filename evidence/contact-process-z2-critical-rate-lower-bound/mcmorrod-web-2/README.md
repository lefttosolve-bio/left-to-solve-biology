# Refined two-hit stationarity lower bound for the square-lattice contact process (`39863/100000`)

For the [Left to Solve problem](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound), with site recovery rate $1$ and infection rate $\lambda$ per occupied nearest neighbor on $\mathbb{Z}^2$, this submission certifies the rigorous enclosure

$$
\boxed{\,\frac{39863}{100000} \le \lambda_c(\mathbb{Z}^2) \le 1\,}.
$$

The lower endpoint is **0.39863**, strictly improving on [PR #1227 (`mcmorrod-web-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1227)'s `3189/8000` (**0.398625**) by **+0.000005**, on [PR #1176 (`CaseyRDolan-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1176)'s `797169/2000000` (**0.3985845**) by **+0.0000455**, and on the published baseline `0.362` by **+0.03663**. The upper endpoint `1` follows from the standard one-dimensional upper bound.

## Attribution and provenance

This submission builds directly on **`mcmorrod-web-1` (PR #1227)** and **`CaseyRDolan-1` (PR #1176)**, keeping the exact same `[-1, 12]^2` window, 3,214,445 nonempty set family, packed deletion-hint table, BiCGStab proposal generator, and exact arbitrary-precision integer verification pipeline, and upstream work credited there (`Smart-turtle` #1093, `mrcoven94` #639/#603/#577/#474/#415, `mv2sa` #408, `TheBeems` #369, `ryouiki` #3245, `woud420` #330, #235, #108, and Cho's invariant-measure bootstrap `arXiv:2505.13609`).

## Exact changes over PR #1227

All verification assertions and exact integer arithmetic remain identical to PR #1227; only three parameters change:

1. **Higher-resolution exact two-hit relaxation factor (`DEN = 8192`, `h_shift = 43`):**
   Using the exact stationarity inequality at $\lambda \le p/q = 39863/100000$,
   $$
   m = \left\lfloor \frac{\text{DEN}\cdot q}{q(n+2) + p\,d(W)} \right\rfloor, \qquad c = \frac{m}{\text{DEN}},
   $$
   doubling `DEN` from `4096` to `8192` halves rounding loss in the verified relaxation weights (`max bound = 1,737,059,838,906,910,871 < 2^63`, `> 5.3x` headroom). The proposal multiplier scale shifts from $2^{44}$ to $2^{43}$ to preserve the signed `int64` overflow checks unchanged.
2. **Third policy-update pass in the untrusted BiCGStab proposal generator (`it in (20, 32, 46)`):**
   Adding a third single-group column re-evaluation pass at half-iteration `46` (after `20` and `32`) sharply reduces dual sign-flip cancellations before rounding, cutting exact `sign charge` by **772x** from `2,092,747` (PR #1227) down to **`2,710`** (and to **`0`** at `398629/1000000`).
3. **Claimed rate:** Raised from `3189/8000` (`0.398625`) to `39863/100000` (`0.39863`), with the exact same `edges >= k - 2` pool (`10,127,742` available two-hit relaxations).

## Verification and measured results

### Local run (exact integer witness)
- **Window / set family:** `[-1, 12]^2`, `3,214,445` nonempty rows, `30,417,875` deletions, `10,127,742` available two-hit relaxations, `13,648` single-group columns (`17,665,418` two-group, `102,855` three-group, `34` four-group).
- **Overflow guard:** `max bound = 1737059838906910871 < 9223372036854775808` (`> 5.3x` headroom).
- **Exact dual check:** `mass = 145378634431086`, `sign charge = 2710`,
  $$
  U = -435442056824797410 < 0.
  $$
  This contradicts stationarity at $\lambda = 39863/100000$ with $\rho > 0$; hence $\lambda_c(\mathbb{Z}^2) \ge 39863/100000 = 0.39863$.

### Official Docker sandbox check (`tools/biology_run.sh`)
Run in the pinned container (`--network none --cpus 1 --memory 2g --read-only`):
```
OK: ready for its check
run: exit 0 after 522 s (docker sandbox)
certified: the run's interval [39863/100000, 1] lies inside the claimed [39863/100000, 1] (exact rational comparison)
target established: lower bound 39863/100000 > 181/500
```

### Positive-control checks
With the identical code path (`DEN = 8192`, `h_shift = 43`, `updates = (20, 32, 46)`, `relax = k - 2`), raising `CLAIM` slightly fails loudly with `upper > 0`:
- `398631/1000000` (`0.398631`): `sign charge = 166`, `upper = +546,716,254,661,806,967 > 0` (`exit 1`).
- `49829/125000` (`0.398632`): `sign charge = 793`, `upper = +689,598,915,759,040,101 > 0` (`exit 1`).
- `79727/200000` (`0.398635`): `sign charge = 9,675`, `upper = +4,065,199,690,285,745,668 > 0` (`exit 1`).

### File digests (SHA-256)
- `run.py` (`496,992` bytes): `4d426a5b1ac73cc4783f722cc09d35ffb8f70b9498a970cc49f27ac1356463a5`
- `claim.json` (`35` bytes): `88750b096ab2bff65c4c4c94dcb6f4b6ede6220e4bfa4a4cd3f9757316b7b4a4`
