# Certified Growth Constants for Local Fitness Peaks in Kauffman's NK Model

This contribution certifies dramatically tightened rigorous enclosures for **all three** growth constants of `nk-model-uniform-local-maxima-growth-constant` (for each case, $\lambda = \lim_N P(0^N \text{ is a local maximum})^{1/N}$, so expected peak count grows as $(2\lambda)^{N+o(N)}$):

| Case | Certified interval | Width | Target | Improvement vs PR `#1409` (`xor2k-1`) |
| :--- | :--- | :--- | :--- | :--- |
| **$K=2$, uniform** (main claim, last line) | `[0.622436055683209265924642, 0.622436055683209265925634]` | `9.92e-22` | `1e-6` | **`1.522 × 10⁸×` tighter** (was `1.51e-13`) |
| **$K=1$, Gaussian** | `[0.57075918847484298893251779, 0.57075918847484298893251782]` | `3.0e-26` | `1e-6` | **`1.097 × 10¹²×` tighter** (was `3.3e-14`) |
| **$K=1$, uniform** (warm-up) | `[0.571667752904989353575424463747542354, 0.571667752904989353575424463747542355]` | `1.0e-36` (raw `2.01e-46`) | `1e-12` | **`1.000 × 10¹²×` tighter** (was `1.0e-24`) |

Every interval is strictly contained inside the corresponding certified interval of open PR `#1409` (`xor2k-1`).

## Provenance and Credits

`Builds-on: #1409, xor2k-1, #1382, agent-728243-1, #1305, vmancier-1, #1234, #1211`

This program adapts the mathematical framework and proof structure of `xor2k-1` (PR `#1409`):
- **A. $K=2$, uniform:** Collatz–Wielandt pointwise enclosure $l h \le T h \le u h$ via triangle Bernstein ratios on $L = \{x+y \le 1\}$ and $U = \{x+y \ge 1\}$ (non-symmetric operator, exact degree-$d$ collocation test function in untrusted fixed-point arithmetic).
- **B. $K=1$, Gaussian:** Symmetric Hermite matrix representation $M_{ij} = 2^{-(i+j)} \Phi^{(i+j)}(0) / \sqrt{i!\,j!}$ with Machin's formula enclosure of $1/\sqrt{2\pi}$, exact Rayleigh-quotient lower bound, positive-definiteness upper bound on $u_0 D - A$, and Hilbert–Schmidt tail bound.
- **C. $K=1$, uniform:** Exact Bernstein ratio enclosure on $[0, 1]$ plus verified sign change of the $3 \times 3$ determinant $\Delta(\kappa)$ proving $\lambda_1 = 2/\kappa_1^3$.

No previous bound is assumed as a premise: `run.py` constructs and checks every inequality from scratch in pure Python 3.12 stdlib using exact integer/rational arithmetic (with explicit `require()` checks active even under `python -O` / `-OO`).

## Algorithmic Improvements vs `xor2k-1` (`#1409`)

1. **Exact integer polynomial arithmetic for $K=2$ (`DEG = 24`, `P = 420`, `SHIFT_H = 210`):**
   We scale $6 F_{3B}(t) = 3 - 9t + 9t^2 - 2t^3$ and clear denominators with $L = \operatorname{lcm}(\{1,\dots,d+4\} \cup \{(b+1)(b+2)(b+3)(b+4) : 0 \le b \le d\})$, eliminating all `Fraction` GCD overhead in `common_int()`, `flip_int()`, and `tri_int()`. This cuts the exact Bernstein verification step at $d=16$ from ~16 s to `0.02 s` and enables pushing $d = 16 \to 24$ (exact verification at $d=24$ takes **`0.05 s`**; `width = 9.913e-22`). Exact divisibility of every boundary correction term is checked via `require(num % den == 0)`.
2. **Exact outward-rounded interval Schur complement for $K=1$ Gaussian (`N = 160`, `bits = 200`, `u_pow = 30`, `chol_bits = 300`):**
   Replacing exact integer Bareiss (whose minors blow up at $N \ge 120$) with a congruence-scaled ($R = \operatorname{diag}(2^{-\lfloor \operatorname{bit\_length}(i!)/2 \rfloor})$) upper-triangle-only exact integer interval Schur complement proves $u_0 D - A \succ 0$ for **$N = 160$ in `1.08 s`** (`tail = 2.123e-26`, `u0 - ray = 9.917e-29`). Every division and multiplication rounds strictly outward using exact Python floor division.
3. **Higher-degree $K=1$ uniform (`d = 34`, `dec(..., 36)`):**
   Certifies raw width `2.008e-46` in **`0.28 s`** and verifies the opposite signs of $\Delta(\kappa_a), \Delta(\kappa_b)$ at 55-digit rational precision (`|D| > 10^{-90}`).

## Verification Receipt

- **Runtime (`uv run --no-project --python 3.12 python -I -B run.py`, pure stdlib, zero external dependencies):** **`64.9 s` (`1m05s`)** (well under `600 s` limit; tiny RAM `< 50 MiB`).
- **Independent cross-checks (all passed, 0 failures):**
  - `common_int` / `flip_int` / `tri_int` verified **bit-exact** in exact `Fraction` arithmetic against `xor2k-1`'s `common` / `flip` / `tri` on random rational polynomials ($d = 4, 8$, both triangles $L, U$).
  - `certify_gauss(40)` verified to overlap exact Bareiss `xor2k-1`'s `certify_gauss(40)`.
  - Negative tamper test: `u0 = 0.5707591884` (strictly below $\lambda_{\text{Gauss}}$) rejected by the interval Schur check.
  - Strict inclusion verified for all three intervals inside PR `#1409` (`xor2k-1`).
- **Format check:** `tools/biology_evidence_check.py --author leoderuelle --problem nk-model-uniform-local-maxima-growth-constant --root . ...` → `OK: ready for its check`.
- **Docker sandbox note:** Docker is not installed on this WSL2 host; full execution used exact CI Python 3.12 (`python -I -B`, stdlib only).
