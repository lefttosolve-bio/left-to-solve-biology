# Certified Upper Bound `lambda <= 4411/1000 = 4.411` on Klarner's Constant (Growth Constant of Lattice Animals)

This submission rigorously certifies that the asymptotic growth constant $\lambda = \lim_{n\to\infty} A(n)^{1/n}$ of fixed square-lattice polyominoes (Klarner's constant) satisfies
$$\lambda \le \frac{4411}{1000} = 4.411.$$
This improves the best published upper bounds — Klarner–Rivest (1973) `4.649551`, Barequet–Shalah (2022) `4.5252`, and Vuong Bui (May 2026, `arXiv:2511.00461`) `4.5238` — by **`-0.1128`**, and passes the problem's milestone $\lambda < 4.5$ by nearly `0.09`. The lower endpoint `400253/100000 = 4.00253` in `claim.json` is the published rigorous lower bound of Barequet, Rote & Shalah (2015/2016), not recomputed here.

## Mathematical Proof: 2-Level FIFO-Queue (BFS) Local-Context Tree Grammar

### 1. Unique BFS Spanning Tree of a Fixed Polyomino
Translate every fixed polyomino $P \subset \mathbb{Z}^2$ of size $n$ uniquely so that its lexicographically smallest cell (minimum $y$, then minimum $x$) is the origin $(0,0)$. Run deterministic breadth-first search (BFS) from $(0,0)$ with fixed neighbor order `DIRS = (E, N, W, S) = ((1,0), (0,1), (-1,0), (0,-1))`, maintaining a FIFO queue $Q$ initialized to $[(0,0)]$ and a visited/blocked set $V$ initialized to
$$V_0 = \{(0,0)\} \cup \{(x,y) \in \mathbb{Z}^2 : y < 0 \text{ or } (y = 0 \text{ and } x < 0)\}.$$
When a cell $u$ is popped from $Q$, each neighbor $v = u + d$ ($d \in \text{DIRS}$) not yet in $V$ is added to $V$; if $v \in P$, $v$ is appended to $Q$ as a child of $u$ with edge label $d$. This produces a unique rooted edge-labeled tree $T(P)$ on $n$ vertices that uniquely determines $P$.

### 2. Inductive FIFO-Queue State `(K, Qa)` and 2-Level Super-Node Partition
Partition the vertices of $T(P)$ into 2-level super-nodes rooted at every even-depth vertex $u \in T(P)$: each super-node consists of $u$ together with its odd-depth children $C_u$ (consuming $1 + |C_u|$ cells), and its outgoing pointers are the even-depth grandchildren $G = \bigsqcup_{c \in C_u} C_c$. Every vertex of $T(P)$ belongs to exactly one super-node, so the super-node sizes sum to $n$.

Assign each even-depth node $u$ a finite state $(K, Q_a) \in 2^{B_4} \times 2^{B_2}$ ($B_R = \{(x,y) : |x|+|y| \le R\}$) satisfying two inductive invariants at the exact instant $u$ is popped from $Q$:
- **(IH1)** For every offset $v \in K$, $u + v \in V_{\text{real}}(\text{at pop of } u)$ (already examined/blocked).
- **(IH2)** For every offset $q \in Q_a$, $u + q \in Q_{\text{real}}(\text{at pop of } u)$ (currently sitting in $Q$ strictly behind $u$).

**Base case** ($u = (0,0)$): $K_0 = B_4 \cap V_0 \subseteq V_{\text{real}}$ and $Q_a = \emptyset \subseteq Q_{\text{real}}$.

**Inductive step:** Assume (IH1) and (IH2) hold when $u$ is popped.
1. $u$ can only select children $C_u = [c_1, \dots, c_m] \subseteq \text{DIRS} \setminus K$ (by IH1). After $u$ is popped, all of $N_1(u)$ is in $V_{\text{real}}$, and $c_1, \dots, c_m$ sit **consecutively** at the back of $Q$, strictly behind every $w \in u + Q_a$.
2. Because $Q$ is FIFO, every $w \in u + Q_a$ is popped strictly before $c_1$, adding $N_1(w)$ to $V_{\text{real}}$. Thus when $c_1$ is popped, $V_{\text{real}}$ contains
   $$V_{\text{after}}(u) = (u + K) \cup \{u\} \cup N_1(u) \cup \bigcup_{w \in u + Q_a} (\{w\} \cup N_1(w)).$$
3. Because $c_1, \dots, c_m$ are contiguous in $Q$, they are popped **immediately one after another** with zero intervening nodes: when $c_i$ is popped, $V_{\text{real}}$ contains $V_{\text{cur}} = V_{\text{after}}(u) \cup \bigcup_{j<i} N_1(c_j)$, so $C_{c_i} \subseteq (c_i + \text{DIRS}) \setminus V_{\text{cur}}$. Their children $G = [g_1, \dots, g_r] = C_{c_1} + \dots + C_{c_m}$ are pushed **consecutively** to the back of $Q$.
4. When grandchild $g_j$ is popped, all earlier grandchildren $g_1, \dots, g_{j-1}$ have already been popped (adding $\bigcup_{i<j} N_1(g_i)$ to $V_{\text{real}}$) and all later grandchildren $g_{j+1}, \dots, g_r$ remain in $Q$ behind $g_j$. Restricting to $B_4$ and $B_2$ preserves (IH1) and (IH2) at every $g_j$.

### 3. Exact Integer Supersolution Certificate
The reachable states form a finite positive polynomial system $Y_s = F_s(Y; z)$ ($14{,}441$ states) with nonnegative integer coefficients whose root series $Y_0(z) = \sum_{n\ge 1} B(n) z^n$ satisfies $B(n) \ge A(n)$ for every $n \ge 1$ (since $P \mapsto \text{derivation}(P)$ is injective).

`run.py` performs two independent checks:
1. **Combinatorial self-test:** enumerates all $3{,}792$ fixed polyominoes of sizes $n = 1..8$, verifies (IH1) and (IH2) on every node of every BFS tree, and checks $B(n) \ge A(n)$ for $n = 1..8$.
2. **Exact integer supersolution:** at exact rational $z = 1000/4411$, constructs a strictly positive vector $Y_{\text{int}}/2^{40}$ and checks $F_s(Y_{\text{int}}/2^{40}; z) \le Y_{\text{int}}[s]/2^{40}$ for all $14{,}441$ states in **exact arbitrary-precision Python integer arithmetic**. By monotonicity of $F$, $\sum_{n\ge 1} A(n) z^n \le Y_0(z) \le Y_{\text{int}}[0]/2^{40} < \infty$, proving $\lambda = \lim_{n\to\infty} A(n)^{1/n} \le 1/z = 4411/1000 = 4.411$.
