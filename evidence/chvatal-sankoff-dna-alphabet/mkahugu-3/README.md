# Optimal weights for the cover of #412: $\gamma_4 < 1595/2369$

## Claim

For independent uniform words of length $n$ on a four-letter alphabet, let $L_n$ be the length of their longest common
subsequence and $\gamma_4 = \lim_{n\to\infty} \mathbb{E}[L_n]/n$. This contribution certifies

$$0 \le \gamma_4 < \frac{1595}{2369} \approx 0.6732798649.$$

Exact comparisons: $1595 \times 1007 = 1606165 < 1606182 = 678 \times 2369$, so this is below the bound $678/1007$ of
pull request #511 (ours, `mkahugu-2`); and $1595 \times 352 = 561440 < 561453 = 237 \times 2369$, so it is below the
bound $237/352$ of pull request #412. The relative improvement is about 10.6 parts per million over #511 and 23.2 over
#412. It is a small refinement.

## Credit, and what is ours

**The method and the script are the work of `mrcoven94`, pull request #412**
(https://github.com/lefttosolve-bio/left-to-solve-biology/pull/412): the fractional backtracking distribution with
symmetric tie splitting, the cover construction, `verify_cover()` and the exact integer `certify()`. That work in turn
credits `mv2sa-1` (#401), `woud420-2` and predecessors including `mkahugu-1` (#234); its docstring is kept verbatim in
`run.py`. Please read the README of #412 for the proof and its error analysis: nothing in that argument is changed
here, and this contribution inherits its correctness from #412 entirely.

**Our contribution is only the weights** $(\alpha, c_0, \dots, c_4)$, as in #511. The differences from the `run.py`
of #412 are confined to `main()`:

| Parameter | #412 (`mrcoven94`) | #511 (`mkahugu-2`) | This contribution |
| :--- | :--- | :--- | :--- |
| $\alpha$ | `349/100` | `139/40` | `1723639/500000` |
| $c_0$ (`000`) | `0.18751844` | `0.18781774` | `47156347/250000000` $= 0.188625388$ |
| $c_1$ (`001`) | `0.17575320` | `0.17474257` | `83246807/500000000` $= 0.166493614$ |
| $c_2$ (`010`) | `0.16649308` | `0.16679166` | `83632851/500000000` $= 0.167265702$ |
| $c_3$ (`011`) | `0.15653565` | `0.15788388` | `83246807/500000000` $= 0.166493614$ |
| $c_4$ (`012`) | `0.15772518` | `0.15793251` | `1583591/10000000` $= 0.1583591$ |
| Power steps before `certify()` | `46` | `20` | `46` |
| Bound passed to `certify()` | `237/352` | `678/1007` | `1595/2369` |

The cover is built exactly as in #412 (same guide weights, same size limit).

## How these weights were chosen (untrusted; not part of the proof)

In #511 the weights came from a floating-point search. Here they come from solving the weight problem for this cover.
Write $a = \log\alpha$ and $y_s = \log(4c_s)$. Every entry of the weighted transfer matrix $B$ is a sum of
exponentials of linear forms in $(a, y)$, so $\log\rho(B)$ is convex in $(a, y)$ (Kingman, 1961), and the bound
$-\sum_s f_s y_s / (32a)$, with $f = (4, 12, 12, 12, 24)$, is a ratio of linear functions. Minimising the bound
subject to $\rho(B) < 1$ therefore has no spurious local optima. Its first-order conditions say that, under the
stationary edge measure $u_i w_{ij} v_j/\rho$ built from the left and right Perron vectors, the share of consumed
letters having pattern $s$ equals $f_s/64$, and that the derivative of $\log\rho$ along the ray through the origin
vanishes. We solved these conditions by Newton's method (five unknowns, since $\rho$ and the bound depend on $c_1$
and $c_3$ only through $c_1 c_3$), which took 17 evaluations of the Perron vectors on one CPU core.

In floating point, on the cover built on our machine, the infimum of the bound over all weights is about
$0.6732791$, supported from below by the tangent-plane inequality of the convex function at the solution. **That
figure is a floating-point diagnostic, not a certified statement, and is not claimed.** The weights above are the
solution moved inward by a relative $10^{-6}$ so that the exact certificate has room, then rounded to nine decimals.
If the figure is right, weights alone cannot take this cover below about $0.6732791$: the certified value here is
within $8 \times 10^{-7}$ of that, and further progress needs a different cover or richer weights.

None of this is trusted. As in #412 and #511, floating point only proposes a witness; `verify_cover()` and the exact
integer `certify()` decide, and a bad proposal makes `certify()` fail rather than produce a wrong bound.

## Reproduction, and a warning about run time

`run.py` prints `{"interval": ["0", "1595/2369"]}` on its last line. Our measurements, each on one core with 2 GiB and
no network:

- `tools/biology_run.sh` in the repository's container on an Apple-silicon machine: exit 0 after 201 s in one run
  and 196 s in a second run of this exact folder, claim certified by exact rational comparison both times. (The pull
  request text first quoted 196 s and this file 201 s; they are two separate runs of the same script.) A third run of
  the published `run.py` on the same machine by a second agent, outside `biology_run.sh` but with the same limits,
  took 220 s. The cover built there has 4,912,508 rows.
- An independent replay by a second agent on a rented x86_64 core (Python 3.12, NumPy 2.2.6): pass in 595.9 s, peak
  memory 1430 MiB, 4,911,855 rows, minimum coordinate 25,394,381, minimum slack 16,986,822,050, largest integer price
  188,625,388. On that machine a negative control with the bound `2020/3001` (below the analytic value of these
  weights) was rejected by `certify()`, as it must be.
- A later replay on a slower rented x86_64 core (Xeon, 2.20 GHz): the certificate passed, but only after 657 s, which
  is over the 600 s limit. On that same core the script of #412 took 666 s.

**The first x86 replay finished only four seconds inside the 600 s limit, and the replay on the slower core went 57 s
over it.** This script runs as long as that of #412 (same
cover, same 46 power steps); 20 steps, as used in #511, are not enough at these weights, because they sit closer to
the boundary $\rho = 1$ (40 steps sufficed in our tests on the Apple-silicon cover). On a slow core it times out.
For that reason #511 is left unchanged as the faster, already replayed claim, and this folder is offered separately.

The cover differs slightly between the two platforms because its construction uses 32-bit floating point as a
heuristic; each run verifies the cover it has built, and the certificate passed on both.

This does not determine $\gamma_4$; it is an upper bound, pending the repository's own reproduction and review.
