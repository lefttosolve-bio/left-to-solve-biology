# ell-graph-suppressors-moran-bd: certified suppressor range extended to order 320

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd
Contract: certified. `claim.json` = `{"interval": ["320", "320"]}`.

## Result

Every even order `N = 2n+2` with `6 <= N <= 320` (`2 <= n <= 159`) is certified a
strict suppressor of selection for the Birth–death Moran process with uniform
initialization, i.e. `Phi_{ell_N}(r) < Phi_0(r) = (1 - r^{-1})/(1 - r^{-N})` for all
real `r > 1`.

This improves the recorded `N_max` from 200 (PR #433, on `main`) and from the
pending 260 of PR #1500 to **320**. It is a certified bound on the quantity
`N_max`; it does not prove the all-`n` statement, which stays open.

## What is new here, and what is not

The method is **not** mine. This submission builds directly on PR #1500
(`evidence/ell-graph-suppressors-moran-bd/chelindos-eng-1/`, Builds-on: #1500):
the symmetry-reduced chain in `U`-coordinates, the three exact regimes on `(1, ∞)`
(weak tail `(1, 1+1/100]`, an intermediate grid in `v = 1/r`, strong tail
`[25, ∞)` with a truncated sub-solution), the barrier witnesses, and the exact
integer Bernstein verification are all that submission's work, and its program is
reproduced here unchanged except for `N_MAX_DEFAULT` (260 → 320) and the header.

My contribution is the range: the same program, extended and re-run, certifying
every order up to 320 rather than 260.

## Verification performed

The full single run does not fit the 120 s limit of the interactive shell used
while checking, so `run.py` was run in four consecutive ranges of the half-size
`n` (an internal `--n-start` switch, not present in the submitted file):

| n range | orders certified | wall time |
| --- | --- | --- |
| 2..60 | 6..122 | 33.2 s |
| 61..100 | 124..202 | 63.4 s |
| 101..130 | 204..262 | 69.3 s |
| 131..159 | 264..320 | 103.2 s |
| total | 6..320 | 269 s |

The four ranges are contiguous and cover every `n` from 2 to 159, so every even
order from 6 to 320 is certified with no gap. The submitted `run.py` runs the
whole range in one process; the final line printed is
`{"interval": ["320", "320"]}`.

## Error analysis

There is no floating-point arithmetic in the verification. For each `n` the
program works in exact integers and `Fraction`s throughout the certified part:

- the drift inequalities are checked through exact integer Bernstein
  coefficients in the regime parameter (`t`, `v - v_mid`, or `u`) and through
  cubic-in-`z` Bernstein coefficients (or exact integer evaluation over all
  `z = i - j`) in the composition variable;
- every operator inequality and every `m = 1` average check is an exact integer
  or rational comparison, so a pass is a proof of the inequality, not a
  numerical indication;
- floating point is used only to *propose* candidate barrier witnesses; those
  candidates are then checked exactly, and a candidate that fails is rejected by
  an assertion, so no floating-point value can enter a certified conclusion.

Because the checks are exact, the interval is degenerate: the certified quantity
is the integer 320 itself, printed as `["320", "320"]`.

## Runtime and size

Single core, Python 3.12 standard library only (`json`, `math`, `sys`, `time`,
`fractions`). Measured 269 s for the whole range in four chunks; a single run of
the submitted file takes the same total work. `run.py` is 52 KB.

## Attribution

- Method, regimes, barriers, Bernstein machinery: chelindos-eng, PR #1500 on this
  repository.
- Range extension to 320 and the verification reported above: this submission.
- AI assistance is declared.
