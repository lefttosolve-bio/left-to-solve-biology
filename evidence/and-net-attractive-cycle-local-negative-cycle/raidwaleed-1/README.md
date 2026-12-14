# Certified Disproof: A 16-Dimensional And-Net with an Attractive Cycle and No Local Negative Cycle

## Result

We **settle in the negative** the open question posed by Paul Ruet (*Negative local feedbacks in Boolean networks*, arXiv:1512.01573, Section 3.4 & Conclusion; *Discrete Appl. Math.* 221:1–17, 2017):

> *"Do and-nets with an attractive cycle (a not necessarily antipodal one) have a local negative cycle?"*

**Answer: NO.** We construct an explicit $\mathbb{Z}_4$-symmetric **$16$-dimensional Boolean and-net** $f : \mathbb{F}_2^{16} \to \mathbb{F}_2^{16}$ together with an explicit **attractive cycle $\theta$ of length $32$** in its asynchronous state graph $\Gamma(f)$ such that:
1. For every state $x \in \theta$, the Hamming distance $d(x, f(x)) = 1$ and $f(x)$ is the next state on $\theta$ (making $\theta$ a deterministic trap in $\Gamma(f)$).
2. For **every** state $x \in \mathbb{F}_2^{16}$ (all $2^{16} = 65{,}536$ states verified exhaustively), the local interaction graph $G(f)(x)$ contains **no negative cycle**.
3. Moreover, $f$ has **zero fixed points** across all $65{,}536$ states.

`run.py` prints `{"interval": ["0", "0"]}` (disproof / counterexample).

## Explicit 16-Dimensional Construction

Partition the $16$ coordinates into four $\mathbb{Z}_4$-symmetric layers of size $4$ (indices $i \in \mathbb{Z}_4 = \{0,1,2,3\}$):
- **Base layer** $b_i = i$,
- **Gate layer** $p_i = 4 + i$,
- **Copy layer** $r_i = 8 + i$,
- **Delay layer** $q_i = 12 + i$.

The $16$ conjunctive coordinate functions (pure and-net, $P_v \cap N_v = \emptyset$ for all $v$) are:
$$\begin{aligned}
f_{b_i}(x) &= (1 - x_{b_{i+2}})(1 - x_{r_{i+2}})(1 - x_{q_{i+1}}), \\
f_{p_i}(x) &= x_{b_i}\, x_{r_i}\, (1 - x_{p_{i+1}}), \\
f_{r_i}(x) &= x_{b_i}, \\
f_{q_i}(x) &= x_{p_i}\, (1 - x_{q_{i-1}}).
\end{aligned}$$

### Why This Resolves Ruet's Critical-Pair Obstruction
In Ruet's $12$-dimensional fixed-point-free and-net $(b_i, p_i, r_i)$ without local negative cycles, the cyclic attractor fails to be an attractive cycle solely because turning off $b_{i-1}$ simultaneously destabilizes both $p_{i-1}$ and $r_{i-1}$ ($d(x, f(x)) = 2$). Adding the delay layer $q_i$ with mutual inhibitions $p_{i+1} \to^- p_i$ and $q_{i-1} \to^- q_i$ strictly serializes every transition to $8$ single-bit updates per quarter-period:
$$\{b_{i-1}, r_{i-1}, p_{i-1}, q_{i-1}\} \xrightarrow{+b_i} \xrightarrow{+r_i} \xrightarrow{+p_i} \xrightarrow{-p_{i-1}} \xrightarrow{-q_{i-1}} \xrightarrow{+q_i} \xrightarrow{-b_{i-1}} \xrightarrow{-r_{i-1}} \{b_i, r_i, p_i, q_i\},$$
yielding a length-$32$ non-antipodal attractive cycle while keeping every elementary negative cycle of $G(f)$ delocalized.

## Verification

`run.py` runs in pure Python 3.12 standard library (`json`, `time`), using 100% exact integer/bitmask arithmetic, zero floating-point operations, and zero `assert` statements (safe under `python -O`):
1. **And-net validity:** Checks $P_v \cap N_v = \emptyset$ for all $v \in \{0,\dots,15\}$.
2. **Attractive cycle verification:** Explicitly verifies all $32$ states of $\theta$ are distinct, $f(x^{(t)}) = x^{(t+1 \bmod 32)}$, and $d(x^{(t)}, f(x^{(t)})) = 1$.
3. **Exhaustive literal local-graph check ($2^{16} = 65{,}536$ states):** For every $x \in \mathbb{F}_2^{16}$, builds $G(f)(x)$ directly from finite differences $f_i(x \oplus e_j) \neq f_i(x)$, finds all strongly connected components via Tarjan's algorithm, and verifies a consistent signed 2-coloring of every SCC (confirming 0 local negative cycles and 0 fixed points).
4. **Independent global cross-check:** Exhaustive DFS over all elementary cycles of $G(f)$ verifies Richard–Ruet's delocalizing-triple condition independently (0 unkilled negative cycles).
5. **Positive control:** Verifies both checkers detect a local negative cycle on a $3$-dimensional attractive-cycle and-net.

Runtime on 1 CPU core: ~2–3 seconds (well under the 600 s limit).

## References

- P. Ruet, *Negative local feedbacks in Boolean networks*, Discrete Applied Mathematics 221 (2017), 1–17 (arXiv:1512.01573).
- A. Richard and P. Ruet, *From kernels in directed graphs to fixed points and negative cycles in Boolean networks*, Discrete Applied Mathematics 161 (2013), 1106–1117.
