# Exact Optimality Proof for the 2D HP Square-Lattice Benchmark S85 ($E^* = -53$)

## Result

This submission resolves the classic 2D square-lattice HP protein-folding benchmark **S85** (Unger–Moult; Lesh–Mitzenmacher–Whitesides, RECOMB 2003) by proving that the best known energy $E^* = -53$ (i.e., $C^* = 53$ non-bonded H–H topological contacts) is **strictly optimal**:

$$C^*(S85) = 53 \quad \Longleftrightarrow \quad E^*(S85) = -53.$$

This answers the optimality half of `problems/hp-2d-square-benchmark-100mers.json` (*"give a certified proof that -48, -50 or -53 is optimal, i.e. a certified lower bound on E matching the best known fold"*).

## Proof of Upper Bound ($C(c) \le 53$, i.e. $E(c) \ge -53$)

The sequence `S85` has length $85$, contains exactly $N_H = 59$ hydrophobic (`H`) residues, and contains exactly $B_{HH} = 49$ consecutive (`H`–`H`) chain bonds.

Let $c: \{1, \dots, 85\} \to \mathbb{Z}^2$ be any valid self-avoiding walk fold of `S85`, and let $S = \{c(i) : s_i = \text{H}\} \subset \mathbb{Z}^2$. Because $c$ is injective, $|S| = 59$.

1. **Row/column projection bound on edge perimeter:** Let $R = \{y \in \mathbb{Z} : \exists x,\ (x, y) \in S\}$ and $C = \{x \in \mathbb{Z} : \exists y,\ (x, y) \in S\}$ be the sets of non-empty rows and columns of $S$, with $r = |R|$ and $c = |C|$. Since $S \subseteq C \times R$, we have $r \cdot c \ge |S| = 59$.
2. For each non-empty row $y \in R$, the leftmost site $(x_{\min}(y), y) \in S$ has left neighbor $(x_{\min}(y)-1, y) \notin S$, and the rightmost site $(x_{\max}(y), y) \in S$ has right neighbor $(x_{\max}(y)+1, y) \notin S$, yielding at least $2$ distinct horizontal edges in the edge boundary $\partial S$. Summing over all $r$ rows gives at least $2r$ horizontal boundary edges. Symmetrically, the $c$ non-empty columns contribute at least $2c$ vertical boundary edges. Since horizontal and vertical edges of $\mathbb{Z}^2$ are disjoint,
   $$|\partial S| \ge 2(r + c).$$
3. **Exact integer AM–GM bound:** For all positive integers $r, c$ with $rc \ge 59$,
   $$(r + c)^2 = (r - c)^2 + 4rc \ge 4 \cdot 59 = 236 > 225 = 15^2,$$
   so $r + c \ge 16$, and therefore $|\partial S| \ge 32$. (Notice this argument requires no connectedness assumption on $S$.)
4. **Handshaking identity in $\mathbb{Z}^2$:** Every vertex of $\mathbb{Z}^2$ has degree $4$, so
   $$2|E(\mathbb{Z}^2[S])| + |\partial S| = 4|S| = 236 \implies |E(\mathbb{Z}^2[S])| \le \frac{236 - 32}{2} = 102.$$
5. **Subtracting bonded H–H edges:** Because $c$ is injective and unit-step, the $49$ consecutive H–H pairs $(i, i+1)$ induce $49$ distinct edges of $\mathbb{Z}^2[S]$, pairwise disjoint from the $C(c)$ non-bonded H–H contact edges $\{c(i), c(j)\}$ ($j \ge i+2$). Hence
   $$C(c) = |E(\mathbb{Z}^2[S])| - 49 \le 102 - 49 = 53.$$

## Witness Fold ($C(c) = 53$)

An explicit 84-move self-avoiding walk on $\mathbb{Z}^2$ (`MOVES_S85` in `run.py`, discovered via offline C++ Replica-Exchange Monte Carlo with pull moves and bond rebridging) attains $C = 53$, matching the upper bound with zero gap.

## Verification & Error Analysis

`run.py` uses pure Python 3.12 standard library and exact integer arithmetic only (zero floating-point operations, zero rounding error, runtime `< 0.1s`). It independently verifies the sequence `S85`, rebuilds all 85 lattice coordinates from `MOVES_S85`, checks unit steps and injectivity, counts all non-bonded H–H contacts (`== 53`), verifies $r + c \ge 16$ both algebraically ($15^2 < 236 \le 16^2$) and exhaustively over $r \in \{1, \dots, 59\}$, checks $(4\cdot 59 - 32)/2 - 49 = 53$, and outputs `{"interval": ["53", "53"]}`.
