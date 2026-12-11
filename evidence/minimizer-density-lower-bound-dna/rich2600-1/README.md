# Optimal-density DNA forward sampling scheme for (w, k) = (4, 5), sigma = 4

**Claim.** There is a forward scheme `f : {A,C,G,T}^8 -> {0,1,2,3}` for `(w, k) = (4, 5)` whose
density is exactly `10923/32768 = 87384 / 4^9`, the Kille et al. (2024) lower bound
`g_4(4,5)`. `claim.json` is the degenerate interval `["10923/32768", "10923/32768"]`.

Note for reviewers: pull request #41 (opened earlier by another contributor) claims the same
case. This is an independently found table and an independent certificate of the same value.

## What `run.py` does (standard library only, integers only, about a second)

The scheme is embedded as a lookup table over all `4^8 = 65536` windows: window index = base-4
value of the window, first character most significant, `A=0, C=1, G=2, T=3`; two bits per
window, four windows per byte (lowest index in the two lowest bits), hexadecimal.

It then enumerates **all** `4^9 = 262144` strings `S`, with `u = S[0:8]`, `v = S[1:9]`, and

1. asserts the forward condition `f(u) <= f(v) + 1` for every `S`;
2. counts the charged contexts `#{S : f(u) != f(v) + 1}` exactly;
3. recomputes `sum_{p | 9} M_4(p) * ceil(p/4)` (with `M_4(p)` the number of aperiodic necklaces,
   by Moebius inversion) and asserts it equals the count: `87384 = 29120*3 + 20*1 + 4*1`;
4. prints the exact density as a `Fraction`, as `{"interval": ["10923/32768", "10923/32768"]}`.

## Error analysis

There is none to make: every quantity is an integer or an exact rational (`fractions.Fraction`);
no floating point is used anywhere. The check is exhaustive over all contexts, so the printed
density is the exact density of the embedded scheme, and the interval is a single point.

## How the table was found (not needed for the check)

Constraint programming (OR-tools CP-SAT 9.11, one worker, presolve off, 224 s). One variable
`f(u)` per window. Each rotation class of 9-letter strings of period `p` must contain exactly
`ceil(p/4)` charged contexts for the bound to be attained, so each class gets one
allowed-assignments (table) constraint on the windows of its rotations listing all cyclic
tuples with `f_r <= f_{r+1} + 1` and exactly `ceil(p/4)` charged steps (168 tuples for `p = 9`,
6 for `p = 3`). Any solution of this feasibility problem is an optimal scheme. An earlier
simulated-annealing table (87506 charged) was passed as a hint.

## Scope

A computation: it certifies the density of one explicit scheme for `(w, k, sigma) = (4, 5, 4)`,
hence that Conjecture 1 of Kille et al. holds in this case. It proves nothing about other
`(w, k)` and is not a proof of the conjecture.

## Used

Model: claude-fable-5-2 (Claude Code). Code: Python, NumPy, OR-tools (search only; `run.py`
needs the standard library only). Reference: Kille, Groot Koerkamp, McAdams, Liu, Treangen,
"A near-tight lower bound on the density of forward sampling schemes", Bioinformatics 41(1),
btae736 (2024).
