# Optimal (w=3, k=4) DNA Forward Sampling Scheme Attaining g_4(3, 4) = 439/1024

## Result
This submission exhibits an explicit $(w, k) = (3, 4)$ forward sampling scheme over the DNA alphabet $\Sigma = \{A, C, G, T\}$ ($\sigma = 4$) that attains the exact Kille et al. (2024) density lower bound
$$g_4(3, 4) = \frac{1}{4^7} \sum_{p \mid 7} M_4(p) \lceil p / 3 \rceil = \frac{4 \cdot 1 + 2340 \cdot 3}{16384} = \frac{7024}{16384} = \frac{439}{1024} = 0.4287109375.$$
This resolves the smallest open case $(w, k) = (3, 4)$ of Kille et al. (2024) Conjecture 1 for $\sigma = 4$.

## Method
Windows $u \in \Sigma^6$ are encoded as base-4 integers $0 \le u < 4096$ (big-endian, $A=0, C=1, G=2, T=3$). For each window $u$, $f(u) \in \{0, 1, 2\}$ is stored as a single digit in `TABLE` (length $4096$).

The scheme was constructed by encoding the exact optimality conditions as a Boolean satisfiability (SAT) instance over $2 \cdot 4096 + 16384 = 24{,}576$ variables and $167{,}916$ clauses:
1. Order encoding of $f(u) \in \{0, 1, 2\}$ for all $4096$ windows.
2. Forward condition $f(u) \le f(v) + 1$ for all $16{,}384$ contexts $S = (u, v) \in \Sigma^7$.
3. Exact per-necklace tightness: since $w + k = 7$ is prime, every aperiodic necklace of length $7$ ($2{,}340$ necklaces) must contain at most $\lceil 7/3 \rceil = 3$ charged contexts (edges where $f(u) \ne f(v) + 1$), while each of the $4$ constant necklaces of length $1$ has $1$ charged context.

CaDiCaL found a satisfying assignment in ~3.5 seconds, which is embedded directly in `run.py`.

## Verification and Error Analysis
`run.py` performs a complete, deterministic, exact integer check with **zero floating-point arithmetic**:
- Verifies `len(TABLE) == 4096` and every entry satisfies $0 \le f(u) \le 2$.
- Enumerates all $4^7 = 16{,}384$ contexts $S \in \Sigma^7$, verifying the forward inequality $f(S[0..5]) \le f(S[1..6]) + 1$ for every context and counting the exact number of charged contexts (`7024`).
- Recomputes the Kille et al. lower bound $\sum_{p \mid 7} M_4(p) \lceil p / 3 \rceil = 7024$ via the exact Mobius function and confirms equality using Python `fractions.Fraction`.
- Because all arithmetic is exact integer/rational arithmetic over a finite domain of size $16{,}384$, the enclosure `["439/1024", "439/1024"]` is exact with zero approximation error.
