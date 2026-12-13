# Tighter rational weights for the four-letter LCS constant: $\gamma_4 < 678/1007$

## Claim

For independent uniform words of length $n$ on a four-letter alphabet, let $L_n$ be the length of their longest common
subsequence and $\gamma_4 = \lim_{n\to\infty} \mathbb{E}[L_n]/n$. This contribution certifies

$$0 \le \gamma_4 < \frac{678}{1007} \approx 0.6732869910625621.$$

This is slightly below the bound $237/352 \approx 0.6732954545454546$ of pull request #412
($678 \times 352 = 238656 < 238659 = 237 \times 1007$). The improvement is about 13 parts per million.

## Credit, and what is ours

**The method and the script are the work of `mrcoven94`, pull request #412**
(https://github.com/lefttosolve-bio/left-to-solve-biology/pull/412): the fractional backtracking distribution with
symmetric tie splitting, the cover construction, `verify_cover()` and the exact integer `certify()`. That work in turn
credits `mv2sa-1` (#401), `woud420-2` and predecessors including `mkahugu-1` (#234); its docstring is kept verbatim in
`run.py`. Please read the README of #412 for the proof and its error analysis: nothing in that argument is changed
here, and this contribution should be judged as a small refinement of it, not as an independent method.

**Our contribution is only the weights** $(\alpha, c_0, \dots, c_4)$. They were found by an untrusted floating-point
search (on GPUs) over the fixed cover of #412, then certified exactly on CPU by the unchanged `certify()`. The
differences from the `run.py` of #412 are confined to `main()`:

| Parameter | #412 (`mrcoven94`) | This contribution |
| :--- | :--- | :--- |
| $\alpha$ | `349/100` | `139/40` |
| $c_0$ (`000`) | `18751844/100000000` | `9390887/50000000` |
| $c_1$ (`001`) | `17575320/100000000` | `17474257/100000000` |
| $c_2$ (`010`) | `16649308/100000000` | `8339583/50000000` |
| $c_3$ (`011`) | `15653565/100000000` | `3947097/25000000` |
| $c_4$ (`012`) | `15772518/100000000` | `15793251/100000000` |
| Power steps before `certify()` | `46` | `20` |
| Bound passed to `certify()` | `237/352` | `678/1007` |

The cover is built exactly as in #412 (same guide weights, same size limit), so `build_cover()` and `verify_cover()`
see the same 4,911,855 reachable rows.

## Why the result is trustworthy, and its error analysis

The trusted part is unchanged from #412. `verify_cover()` checks every row of the cover independently of the search
that produced it, and `certify()` proves the bound in exact integer arithmetic: it rounds the floating-point vector to
integers, then checks a strict inequality on every row and a final strict rational comparison. No floating-point
number enters the proof; the search, the power iteration and the choice of weights only propose a witness, and a bad
proposal makes `certify()` fail rather than produce a wrong bound. Changing the weights therefore cannot make the
argument unsound: it can only make the certificate pass or fail. The power-step count affects only how good the
proposed vector is.

## Reproduction

`run.py` prints `{"interval": ["0", "678/1007"]}` on its last line. Internal measurements, on one core with 2 GiB, no
network, Python 3.12 and NumPy 2.2.6:

- an instrumented replay with a negative control (`673/1000`, correctly rejected): 583.992 s, peak memory 1435.48 MiB;
- on the same core, back to back with the unmodified script of #412: 530.1 s for this script against 567.3 s for #412
  (the difference is the 26 fewer power steps).

These are our own timings, close to the 10-minute limit on slower machines, as the script of #412 is. The exact
certificate reported: minimum coordinate 28,352,269, minimum slack 166,910,378,130, both positive.

This does not determine $\gamma_4$; it is an upper bound, pending the repository's own reproduction and review.
