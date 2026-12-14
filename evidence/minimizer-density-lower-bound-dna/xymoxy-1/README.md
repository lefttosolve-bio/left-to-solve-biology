# Optimal-density forward scheme for DNA at (w, k) = (5, 6)

This certifies the exact density **35747/131072** for the Kille et al.
forward-sampling problem on the four-letter alphabet at `(w, k) = (5, 6)`.
The answer is `g_4(5, 6) = 35747/131072`, so this case of Conjecture 1 is
attained and closed. The certified interval is `["35747/131072", "35747/131072"]`.

## The scheme

Alphabet order is `A < C < G < T`, encoded as `0, 1, 2, 3`. For a
10-letter context (a window length `w+k-1 = 10`), mark every position
holding the least letter present in that context and read the ten marks
as a binary integer with the first position most significant (the mask is
in `1..1023`). The sampled offset `f(window) in {0,1,2,3,4}` is the
corresponding entry of the 1024-entry table `T` in `run.py`. This is a
deterministic forward scheme of the least-letter-mask family. The table
digits (in increasing mask order) have SHA-256
`a8465d47f382aae9ae539dcc4b56a337b51d704bbbd8e9326120952163cbc829`.
Two endpoint conditions hold: `T[1] = 4` (a sole mark at the right end)
and `T[512] = 0` (a sole mark at the left end).

## Why this attains the bound

Let `N = w + k = 11`, `L = N - 1 = 10`. For a context `S` of length 11,
let `u = S[0:10]` and `v = S[1:11]`. Forwardness is
`f(u) <= f(v) + 1`; a context is charged exactly when it is not the case
that `f(u) = f(v) + 1`, i.e. when `f(u) <= f(v)`. The lower bound of
Kille, Groot Koerkamp, McAdams, Liu and Treangen (Bioinformatics 41(1),
2025, btae736) is

    g_4(5, 6) = 4^{-11} * sum_{p | 11} M_4(p) * ceil(p/5),

where `M_4(p)` is the number of aperiodic necklaces of length `p` over
four letters. Since 11 is prime, the only divisors are 1 and 11:
`M_4(1) = 4`, `M_4(11) = (4^11 - 4)/11 = 381300`, hence the charge count
is `4 * 1 + 381300 * 3 = 1,143,904` out of `4^11 = 4,194,304`, giving
`1143904/4194304 = 35747/131072`.

The table was found as a tight binary table for prime length 11, then
lifted through the least-letter mask. The binary lift criterion and the
prime-length reduction follow the argument in mrcoven94's open PR #477
(and the binary certificates of PRs #407, #423, #448). The table itself
was found independently here: a simulated annealing search over the 1024
entries with endpoints `T[1]=4`, `T[512]=0`, minimizing the number of
charged binary length-11 contexts subject to forwardness. The program
`run.py` first re-checks the binary certificate directly: all 2048 binary
length-11 words satisfy forwardness, the total charge count is exactly
560, and the primitive binary rotation classes are tight. It then checks
the DNA scheme directly, without relying on the lift argument.

## Verification and error analysis

`run.py` enumerates all `4^11 = 4,194,304` DNA contexts exactly. It
computes the minimum-letter mask of every context, evaluates the integer
table, asserts `f(u) <= f(v) + 1` for every context, counts charged
contexts, and checks the exact integer identity with the necklace bound
above (including the Mobius/necklace computation from first principles).
There are no floating-point values, no intervals and no approximations:
the enumeration is exhaustive and all arithmetic is integer and
`Fraction`. The expected run time is under a few seconds on one core and
memory is a few megabytes (a list of 4^10 masks). The program uses only
the Python standard library and reads no external files or network.
