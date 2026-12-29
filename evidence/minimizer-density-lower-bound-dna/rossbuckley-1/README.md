# Alphabet-Independent Exact Optimal-Density Forward Sampling Schemes via 2-Mer Independent-Set Tie-Breaking

## Claimed Result

`claim.json` certifies exact attainment of the Kille et al. (2024) universal forward density lower bound for DNA ($\sigma = 4$) at **$(w, k) = (6, 7)$**:

$$d(f) = \frac{15{,}486{,}664}{4^{13}} = \frac{1{,}935{,}833}{8{,}388{,}608} = g_4(6, 7).$$

Using the same alphabet-independent construction, `run.py` simultaneously verifies exact attainment across **all seven** parameter pairs listed in the problem statement — **$(3,4), (4,5), (3,7), (5,6), (6,7), (4,9), (3,10)$** — via both a finite alphabet-independent axiom certificate (valid for every integer alphabet size $\sigma \ge 1$) and direct exhaustive context-by-context enumeration over all **207,048,704** DNA contexts.

## Construction: Anti-Lexicographic 2-Mer Independent-Set Reduction

For any $w \ge 2$, $L = w + k - 1$ with $w \mid L$, $C = w + k = L + 1$, and any window $u \in \Sigma^L$ over an arbitrary totally ordered alphabet $\Sigma$:

1. Let $m = \min_{0 \le i < L} u_i$ and $I(u) = \{i \in \{0,\dots,L-2\} : u_i = m\}$.
2. If $I(u) = \emptyset$ (unique minimum at $L - 1$), output $(L - 1) \bmod w = w - 1$.
3. Otherwise let $M = \max_{i \in I(u)} u_{i+1}$. If $M = m$ (constant-$m$ suffix), output $(\min I(u)) \bmod w$.
4. Otherwise $M > m$, and the optimal anti-lexicographic 2-mer tie set
   $$T(u) = \{i \in \{0,\dots,L-2\} : u_i = m \land u_{i+1} = M\}$$
   cannot contain two adjacent indices (since $u_i = m < M = u_{i+1}$). Hence $T(u)$ is necessarily a **non-empty independent set** of $\{0,\dots,L-2\}$. We output $g(T(u)) \in \{0,\dots,w-1\}$ from a compact table of size $F_{L+1} - 1$ (Fibonacci number minus 1).

Compared to binary minimum-letter mask schemes ($2^L - 1$ states), restricting to anti-lexicographic 2-mer tie sets reduces the table size exponentially from $2^{L-1}$ to $F_{L+1} - 1$:

| $(w, k)$ | $L$ | $C$ | DNA Contexts ($4^C$) | Table Size ($F_{L+1}-1$) | Diffs from `antilex2` | Pure Tie-Breaker? | Exact DNA Density $g_4(w,k)$ |
|---|---:|---:|---:|---:|---:|:---:|---|
| $(3,4)$ | 6 | 7 | 16,384 | 12 | 0 (closed-form) | Yes | `439/1024` (`7,024`) |
| $(4,5)$ | 8 | 9 | 262,144 | 33 | 9 | Yes | `10923/32768` (`87,384`) |
| $(3,7)$ | 9 | 10 | 1,048,576 | 54 | 12 | 3 bridge entries | `209717/524288` (`419,434`) |
| $(5,6)$ | 10 | 11 | 4,194,304 | 88 | 36 | 9 bridge entries | `35747/131072` (`1,143,904`) |
| **$(6,7)$** | **12** | **13** | **67,108,864** | **232** | **97** | **Yes (0 outside $T \bmod 6$)** | **`1935833/8388608` (`15,486,664`)** |
| $(4,9)$ | 12 | 13 | 67,108,864 | 232 | 96 | 4 bridge entries | `5162221/16777216` (`20,648,884`) |
| $(3,10)$ | 12 | 13 | 67,108,864 | 232 | 94 | Yes (0 outside $T \bmod 3$) | `806597/2097152` (`25,811,104`) |

At $(6, 7)$, the entire optimal scheme for **any** alphabet size $\sigma \ge 1$ fits in **232 bytes** (97 overrides relative to leftmost `antilex2`), and every single entry selects an index modulo 6 from $T(u)$ itself.

## Verification (Exact, Zero Floats, Plus Machine-Checked Lean 4 Proofs)

`run.py` does not trust the search that produced the diff tables. In under 20 seconds on 1 CPU (Python 3.12 + NumPy, < 150 MB RAM, no network) it verifies all seven cases by two independent layers:

1. **Universal 5-Axiom Check (all $\sigma \ge 1$)**: Checks range, singleton boundaries, forwardness on all independent-set transitions, unique-anchor exactness (`p1_exact`), cyclic multi-anchor exactness over all cyclic independent sets ($|P| \ge 2$) of length $C$, and period-divisor compatibility ($(C/d)\lceil d/w\rceil = \lceil C/w\rceil$ for every proper divisor $d \mid C$, $d \ge 3$).
2. **Direct Exhaustive DNA Check**: Evaluates `evalUniv` on all $4^L$ length-$L$ DNA windows and checks every length-$C$ DNA context $S \in \{0,1,2,3\}^C$ (all $67{,}108{,}864$ contexts for each $C=13$ case) for zero forward violations ($f(u) \le f(v) + 1$) and exact integer equality with the Möbius necklace bound $\sum_{p \mid C} M_4(p) \lceil p/w \rceil$, reducing the final density via `fractions.Fraction`.

Separately, the full all-$\sigma$ meta-theorem and kernel certifications for all seven families have been formally proved in **Lean 4.37.1** (zero `sorry`, zero `native_decide`, zero external dependencies, standard axioms `[propext, Classical.choice, Quot.sound]` only), archived publicly at:
https://gist.github.com/rossbuckley/158ebd1acbd81248753a4b1779144eb7

## Attribution, Prior Work, and Scope

- This submission builds on Kille, Groot Koerkamp, McAdams, Liu, and Treangen (*Bioinformatics* 41(1), btae736, Dec 2024; doi:10.1093/bioinformatics/btae736).
- On `lefttosolve-bio/left-to-solve-biology`, exact DNA schemes for $(3,4)$ were previously merged in PR #3 (`keddy24`), and open PRs already exist for the remaining spec pairs and several larger pairs using $2^L$ binary minimum-masks / SAT tables (including PRs #41, #44, #45, #46, #83, #84, #96, #622, #407, #423, #477, #520–#524, #841, #1173, #1353). Counterexamples disproving universal Conjecture 1 have also been submitted (PRs #518, #594, #1154).
- Our contribution does **not** claim Conjecture 1 in full generality; its distinct contribution is the exponentially smaller $F_{L+1} - 1$ anti-lexicographic 2-mer independent-set construction (232 bytes at $L=12$, closed form at $(3,4)$), simultaneous exact optimality for all $\sigma \ge 1$, exhaustive 207M-context DNA replay in `run.py`, and accompanying Lean 4.37.1 kernel-checked proofs.
