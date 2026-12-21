# Two-context S/M six-letter tie-breaking upper bound for the DNA Chvátal–Sankoff constant (`1681548681/2500000000`)

For the [Left to Solve problem `chvatal-sankoff-dna-alphabet`](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet), let $X_n, Y_n$ be independent uniform strings of length $n$ over a 4-letter alphabet and $L_n = \mathrm{LCS}(X_n, Y_n)$. This standalone script certifies the rigorous rational enclosure

$$
\boxed{\,\frac{1}{4} \le \gamma_4 = \lim_{n\to\infty} \frac{\mathbb{E}[L_n]}{n} \le \frac{1681548681}{2500000000} = 0.6726194724\,}.
$$

The lower endpoint `1/4` follows by matching equal letters at identical positions. The upper endpoint **`0.6726194724`** strictly improves on:
- **`darbybailey-3` (desk candidate `#13171`, `darbybailey/left-to-solve-biology@72d09a52`)**: `6726248957/10000000000` (`0.6726248957`) by **`-0.0000054233`**,
- **[PR `#1171` (`mkahugu-4`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1171)**: `0.672766` by **`-0.0001465`**,
- the problem benchmark `0.678861544257` by **`-0.00624207`**.

## Attribution and provenance

This submission builds directly on **`darbybailey-3` (`#13171`)** (which carries the physical third symbol through every relabeling and arm exchange for 15 four-letter symbol prices and 187 six-letter tie shapes) and **`mkahugu-4` (PR `#1171`)** (2-context `S`/`M` continuation splitting), along with upstream work credited there (`Smart-turtle` `#1083`, `mrcoven94` `#634`, `#602`, `#516`, `#412`, and the exchange check in `#573`). It is completely standalone (Python 3.12 stdlib + `numpy==2.2.6`, no network, no external data files, assertions required).

## Exact changes over `darbybailey-3`

All score-profile crossing checks, third-symbol transport, reachability expansion (`10,100,000` base vertices $\to$ `13,088,530` lifted vertices), local consistency checks, and exact rational logarithm bounds (`_log_bounds`) remain verbatim from `darbybailey-3`. Three upgrades are added:

1. **Two-context `(S, M)` continuation tie-breaking on all 187 six-letter shapes at $1/10^6$ resolution (`PAIRS`, `Q6_S`, `Q6_M`):**
   - When reading an exact backward DP history from $(n, n)$ to $(2, 2)$, the previous backward step (equivalently, the *next* forward step leaving the corner where a tie is broken) is either a single deletion (`S`) or a forced match (`M`). Conditioning the causal tie-breaking rule $(p_S(s), p_M(s))$ on that context preserves exact probability summation: $0 < p_U(s) < 1$ and $p_U(s) + p_U(\bar{s}) = 1$ for every 6-tuple and both $U \in \{S, M\}$ (exhaustively verified over all $4096$ ordered assignments in `sixth()`).
   - Raising tie probability resolution from $1/1000$ to $1/10^6$ (`DEN_P = 10**6`, keeping strict positivity $0 < p < 1$) uses only **5 `uint8` buckets** (`PAIRS = [(1, 1), (999999, 999999), (999999, 1), (1, 999999), (500000, 500000)]`): codes `0..14` = 15 unproved singles ($p_S = p_M = 1$), `15..89` = $5 \times 15$ proved-tie classes, `90..209` = 120 symmetric match pairs, `255` = sentinel. **Zero expansion of the transition matrix `parts` is required** (it remains $13{,}088{,}530 \times 12$ packed `uint32` words).
   - **Soundness of the 2-context certificate (`certify_sm()`):** For nonnegative integer potentials $u, w \in [0, 2^{31}-1]$ with $u_n = w_n = 0$ and $u_i + w_i \in [1, 2^{31}-1]$ for every $i < n$, `certify_sm()` verifies componentwise in exact `int64` arithmetic (guarded by `12 * pmax * cap < 2^63` and `batch * cap < 2^63`) that
     $$
     S_S(i) = \sum_{\substack{e=(i\to j)\\\text{single}}} \bigl(p_S(e)\,u_j + p_M(e)\,w_j\bigr) < R\,u_i, \qquad
     S_M(i) = \sum_{\substack{e=(i\to j)\\\text{match}}} p_M(e)\,(u_j + w_j) < R\,w_i,
     $$
     with $S_S(i) = 0$ whenever $u_i = 0$, $S_M(i) = 0$ whenever $w_i = 0$, and exact ceiling verification of every entry of `pS` and `pM` against `Fraction` values built from `NEW`, `PAIRS`, `DEN_P`, and `tilt = 3387599 / 1000000`.
     Since every retained history trims terminal singles after its last forced match, a retained single is always followed by another retained step (`S` or `M`), while a retained match may terminate (weight $1$) or continue (`S` or `M`). Letting $\rho = \max_{u_i>0, w_j>0} \max(S_S(i)/(R u_i), S_M(j)/(R w_j)) < 1$ and $K = 1/((1-\rho)\min_{i<n}(u_i+w_i))$, backward induction on remaining length proves $f(i, S) \le \rho K u_i$ and $f(i, M) \le \rho K w_i$, because $f(j, S) + f(j, M) + 1 \le K(u_j + w_j)$. Hence $\mathbb{E}[A^{L_n}\prod (4 c_r)] = O(n+1)$ with $h = D/R$, $c_r = h b_r$, and $A = \mathrm{tilt}/h$, giving the exact rational bound via `upper_scalar(R, NEW, tilt)`.

2. **Exact Perron spectral-gradient tuning on the full `13,088,530`-vertex graph:**
   - Starting from `darbybailey-3`'s exact parameters (`NEW`, `T = 3.398410`, `Q6`), offline left/right Perron spectral-gradient rounds run directly on the exact `13,088,530`-vertex graph moved `34` asymmetric shapes (`17` conjugate pairs) to **opposite** `S` vs `M` tie directions (`63/63` aligned pairs + `17/17` opposite pairs + `27` self-symmetric shapes at `500000/500000`), tuned all `15` `NEW` symbol prices, and lowered `T` to `3387599/1000000`. (Initial tuning on a smaller `1M` cover overfit `T` upward to `3.594`; tuning directly on `13.09M` eliminated transfer error.)

3. **Memory-lean `int32` 2-context proposal solver (`polish_sm()`):**
   - Stores proposed `(u, w)` in `int32` (`cap = 2^31 - 1`), warm-starts from the base cover potential, uses ceiling division `(ts + den - 1) // den` (preventing low-weight floor collapse at $1/10^6$), rescales `den` dynamically to preserve full 30-bit precision, chunks warm-start/rescale/over-relaxation/`uv` checks in `262,144`-row slices, and stops at `44` steps. This cut peak RSS from `2432.7 MiB` down to **`1493.3 MiB`** (`554.7 MiB` headroom under the 2 GiB Docker limit).

## Verification and measured results

### Local exact benchmark (1 CPU, CPython 3.12.16, `numpy==2.2.6`)
- **Cover:** `10,100,000` base vertices $\to$ `13,088,530` lifted vertices (`81,605,164` max `u`, `322,389,006` max `v` during growth).
- **Convergence:** `step 24: 1008747142` $\to$ `step 30: 1000030911` $\to$ `step 36: 1000007464` $\to$ `step 42: 1000002559` (`den = 1000000000`).
- **Exact certification:** `row multiplier = 1000001316`, `minimum batch slack = 4601`,
  $$
  \text{certified upper} = \frac{1681548681}{2500000000} = 0.6726194724.
  $$
- **Runtime / Peak RSS:** `509.6 s` Steam Deck Zen 2 1-core, **`1493.3 MiB`** peak RSS (`554.7 MiB` below the 2 GiB Docker limit).

### Official `unshare` sandbox check (`tools/biology_run.sh`)
Verified with `BIOLOGY_TIMEOUT=600 BIOLOGY_SANDBOX=unshare` (1 CPU, no network):
```
OK: ready for its check
run: exit 0 after 502 s (unshare sandbox)
certified: the run's interval [1/4, 1681548681/2500000000] lies inside the claimed [1/4, 1681548681/2500000000] (exact rational comparison)
target established: upper bound 1681548681/2500000000 < 678861544257/1000000000000
```
- Independent line-by-line and `int32` delta audit passed (zero soundness, overflow, cast, or symmetry bugs).

### File digests (SHA-256)
- `run.py` (`48,494` bytes): `8809e454192215c8d4cd9e5373363fa607c493c9d5b999fc015afae09cca0afb`
- `claim.json` (`47` bytes): `8f97f05caccdb62d902b89a48885cf5c274237f7cbf521148a88b5941e1e15b2`
