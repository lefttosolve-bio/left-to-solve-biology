# Notes on Local Obstructions to Perfect Phylogeny ($r = 6, 7$ Disproof; $r = 2$ Gaps; $r = 4$ $N = 13$ Exclusion; $r = 5$ $N \le 8$)

This note accompanies `evidence/perfect-phylogeny-local-obstructions-four-states/flevmas-1/` and records:
1. Complete self-contained proofs that **$f(6)$ and $f(7)$ do not exist** (via the explicit family $C_m$, $N = 3m$, $k = 2m$, $r = 6$, $m \ge 3$), improving van Iersel, Jones & Kelk (2019, *Syst. Biol.* 68:814–827) from $r \ge 8$ down to $r \ge 6$.
2. An immediate corollary giving an **unconditional** infinite family of minimally incompatible **2-state (binary) characters with gaps** ($C_m^{\text{gap}}$), improving van Iersel–Jones–Kelk's unconditional 4-state-with-gaps construction to the minimum $r = 2$ without any $\text{P} \neq \text{NP}$ assumption.
3. Two additional exact finite results narrowing the remaining open cases $r = 4$ and $r = 5$:
   - **$r = 4$ ($N = 13$ excluded)**: All 371,014 canonical 10-row 4-column compatible cores have zero triple-to-global unary gaps, sharpening Wu & Peng's (Dec 2026, Zenodo `10.5281/zenodo.24711093`) window for a taxon-minimal 6-column minimal obstruction from $N \in \{11, 12, 13\}$ down to **$N \in \{11, 12\}$**.
   - **$r = 5$ ($N \le 8$ exact)**: Exhaustive deletion-witness search proves $\max k = 7$ on $N = 7$ and $N = 8$ taxa, so beating Shutters–Vakati–Fernández-Baca's $f(5) \ge 7$ requires **$N \ge 9$ taxa**.

---

## 1. Proof that $f(6)$ and $f(7)$ Do Not Exist

Fix $m \ge 3$, $N = 3m$, and $X = \{a_t, b_t, c_t : 0 \le t \le m - 1\}$ ordered as $a_t = 3t$, $b_t = 3t + 1$, $c_t = 3t + 2$. Let $B_t = \{x \in X : x \ge 3t + 1\}$. Recall the $2m$ characters of $C_m$:
- $\Omega_A = \{a_0, b_0\} \mid (X \setminus \{a_0, b_0\})$, $\Omega_B = \{a_{m-1}, c_{m-1}\} \mid (X \setminus \{a_{m-1}, c_{m-1}\})$.
- $\beta_j$ ($0 \le j \le m - 2$): $L(\beta_j) = \{x \le 3j - 2\}$, $M(\beta_j) = \{a_j, c_j\}$, $R(\beta_j) = B_{j+1}$, singletons $c_{j-1}$ ($j \ge 1$), $b_j$, $a_{j+1}$ ($\le 6$ states).
- $\alpha_j$ ($0 \le j \le m - 2$): $L(\alpha_j) = (\{x \le 3j + 1\} \setminus \{a_j\}) \cup \{b_{j+1}\}$, $M(\alpha_j) = \{c_j, a_{j+1}\}$, $R(\alpha_j) = \{a_{j+2}\} \cup \{x \ge c_{j+2}\}$ (empty for $j = m - 2$), singletons $a_j$, $c_{j+1}$, $b_{j+2}$ ($j \le m - 3$) ($\le 6$ states).

For a tree $T$ on leaf set $X$ and disjoint nonempty $U, V \subseteq X$, write $U \mid_T V$ iff the minimal spanning subtrees $T[U]$ and $T[V]$ are vertex-disjoint (equivalently, some edge $e \in E(T)$ separates $U$ from $V$).

**Lemma (Crossing Separation Lemma).** *Let $e \in E(T)$ induce $X = U \sqcup V$, and let $S, W \subseteq X$ be disjoint nonempty subsets with $S \mid_T W$. If $S \cap U \neq \emptyset$, $S \cap V \neq \emptyset$, and $W \subseteq V$, then $(U \cup S) \mid_T W$.*

*Proof.* Since $S$ meets both $U$ and $V$, $T[S]$ contains both endpoints of $e$. Since $T[W]$ is connected and disjoint from $T[S]$, $T[W]$ lies in a single connected component $K$ of $T - V(T[S])$. Removing $V(T[S])$ removes $e$, disconnecting the $U$-side $T_U$ from the $V$-side $T_V$; since $W \subseteq V$, $V(K) \subseteq V(T_V)$, so $V(K) \cap U = \emptyset$. The unique edge $e'$ joining $K$ to $T[S]$ separates $K$ (containing $W$) from $T - K$ (containing $T[S]$ and $T_U$, hence $U \cup S$). $\square$

**Theorem 1 (Incompatibility of $C_m$).** *For all $m \ge 3$, $C_m$ is incompatible.*

*Proof.* Suppose $T$ displays $C_m$. We prove by induction on $j \in \{0, \dots, m - 1\}$ that there exists an edge $e_j \in E(T)$ inducing $X = U_j \sqcup V_j$ with $\{b_0, a_j\} \subseteq U_j$ and $B_j \setminus \{b_0\} \subseteq V_j$.
- **Base ($j = 0$)**: $\Omega_A$ separates $\{a_0, b_0\}$ from $X \setminus \{a_0, b_0\} = B_0 \setminus \{b_0\}$.
- **Step ($j \to j + 1$, $0 \le j \le m - 2$)**: Since $c_j = 3j + 2 > 1 = b_0$ and $B_{j+1} = \{x \ge 3j + 4\}$, both $c_j$ and $B_{j+1}$ lie in $B_j \setminus \{b_0\} \subseteq V_j$. In $\beta_j$, $M(\beta_j) = \{a_j, c_j\}$ meets both $U_j$ and $V_j$ and is separated from $R(\beta_j) = B_{j+1} \subseteq V_j$; the Crossing Separation Lemma yields an edge $e_{j+1}$ inducing $X = U_{j+1} \sqcup V_{j+1}$ with $U_j \cup \{a_j, c_j\} \subseteq U_{j+1}$ and $B_{j+1} \subseteq V_{j+1}$. In $\alpha_j$, $b_0 \in L(\alpha_j) \cap U_{j+1}$ and $b_{j+1} \in L(\alpha_j) \cap V_{j+1}$, so $T[L(\alpha_j)]$ contains $e_{j+1}$. Because $M(\alpha_j) = \{c_j, a_{j+1}\}$ is disjoint from $T[L(\alpha_j)]$ and $c_j \in U_{j+1}$, we must have $a_{j+1} \in U_{j+1}$, completing the induction.
- **Contradiction ($j = m - 1$)**: Edge $e_{m-1}$ has $\{b_0, a_{m-1}\} \subseteq U_{m-1}$ and $\{b_{m-1}, c_{m-1}\} \subseteq V_{m-1}$. Both state classes $\{a_{m-1}, c_{m-1}\}$ and $X \setminus \{a_{m-1}, c_{m-1}\}$ of $\Omega_B$ cross $e_{m-1}$, contradicting that $T$ displays $\Omega_B$. $\square$

**Theorem 2 (Minimal Incompatibility).** *For all $m \ge 3$, every proper subset $C_m \setminus \{\chi\}$ is displayed by its closed-form spine tree ($A, B, H_{\beta_j}, H_{\alpha_j}$).*

*Proof.* On a spine tree $(G_0, \dots, G_s)$, a single cherry $G_p = (x, y)$ has $V(T[G_p]) = \{x, y, w_p\}$ containing no spine vertices; any other non-singleton block $S$ spans the spine interval $[\ell(S), r(S)]$ between its extreme attachments. Thus a character is displayed whenever pairwise non-singleton blocks either include a disjoint single cherry or have disjoint spine intervals:
- **Tree $A$** (monotone in taxon index): $\Omega_A$ splits $\{a_0, b_0\}$; every $\beta_i$ satisfies $L < M < R$; every $\alpha_i$ has cherry $M = (c_i, a_{i+1})$ and $r(L) = \text{pos}([b_{i+1}]) < \text{pos}((c_{i+1}, a_{i+2})) = \ell(R)$.
- **Tree $B$** ($[b_0]$ at $0$; $[b_{t+1}]$ at $2t + 1$, $(a_t, c_t)$ at $2t + 2$; $[a_{m-1}], [c_{m-1}]$ at $2m - 1, 2m$): $\Omega_B$ occupies $\{2m - 1, 2m\}$; every $\beta_i$ has cherry $M = (a_i, c_i)$ at $2i + 2$ with $r(L) = 2i < 2i + 1 = \ell(R)$; every $\alpha_i$ has $r(L) = 2i + 1 < 2i + 2 = \ell(M)$ and $r(M) \le 2i + 4 < 2i + 5 = \ell(R)$ (since $b_{i+2}$ at $2i + 3$ is excluded from $R(\alpha_i)$).
- **Hybrids $H_{\beta_j}$ and $H_{\alpha_j}$** (prefix $0 \dots 2j + 1$; transition $2j + 2, 2j + 3$; suffix $t = j + 1 \dots m - 2$ with $[b_{t+1}]$ at $2t + 2$, $(a_t, c_t)$ at $2t + 3$; $[a_{m-1}], [c_{m-1}]$ at $2m, 2m + 1$):
  - $\Omega_A$ occupies $\{0, 1\}$, $\Omega_B$ occupies $\{2m, 2m + 1\}$ in both trees.
  - $\beta_i$ ($i < j$): $r(L) \le 2i - 1 < 2i = \ell(M)$ and $r(M) = 2i + 2 < 2i + 3 = \ell(R)$.
  - $\beta_i$ ($i > j$): cherry $M = (a_i, c_i)$ at $2i + 3$, $r(L) \le 2i + 1 < 2i + 2 = \ell(R)$.
  - $\beta_j$ on $H_{\alpha_j}$ ($c_j$ at $2j + 2$, $b_{j+1}$ at $2j + 3$): $r(L) \le 2j - 1 < 2j = \ell(M)$ and $r(M) = 2j + 2 < 2j + 3 = \ell(R)$.
  - $\alpha_i$ ($i < j$): cherry $M = (c_i, a_{i+1})$ at $2i + 2$, $r(L) = 2i + 3 < 2i + 4 \le \ell(R)$ (for $i = j - 1$, $b_{j+1}$ is excluded from $R$).
  - $\alpha_i$ ($i > j$): $r(L) = 2i + 2 < 2i + 3 = \ell(M)$ and $r(M) \le 2i + 5 < 2i + 6 = \ell(R)$.
  - $\alpha_j$ on $H_{\beta_j}$ ($b_{j+1}$ at $2j + 2$, $c_j$ at $2j + 3$): $r(L) = 2j + 2 < 2j + 3 = \ell(M)$ and $r(M) \le 2j + 5 < 2j + 6 = \ell(R)$. $\square$

**Corollary (Unconditional 2-State with Gaps).** Replacing all states not used in Theorem 1 by gaps leaves $\Omega_A = \{a_0, b_0\} \mid (X \setminus \{a_0, b_0\})$, $\Omega_B^{\text{gap}} = \{a_{m-1}, c_{m-1}\} \mid \{b_0, b_{m-1}\}$, $\beta_j^{\text{gap}} = \{a_j, c_j\} \mid B_{j+1}$, and $\alpha_j^{\text{gap}} = \{b_0, b_{j+1}\} \mid \{c_j, a_{j+1}\}$, giving an unconditional minimally incompatible family of $2m$ binary characters with gaps for all $m \ge 3$ (verified by PIG-PEO for $m = 3 \dots 8$).

---

## 2. Related Exact Progress on $r = 4$ and $r = 5$ (Reported for Reference)

- **$r = 4$, exclusion of $N = 13$ taxa for 6-column minimal obstructions**: Building on Wu & Peng (Dec 2026), at $N = 13$ any taxon-minimal 6-column minimal obstruction must have a 4-column connected component $K$ of the disconnected-pair graph $D$ where all 6 columns are 4-state, every edge of $D[K]$ has deficit 1, $|\text{patterns}(K)| = 10$, and removing a spanning-tree leaf of $D[K]$ leaves one of the 1,658 compatible 8-row 3-column tables. Extending all 1,658 tables across all 3 parents and all 118 six-edge 2-component $4 \times 4$ forests (mod $S_4$) yields **371,014** canonical 10-row 4-column compatible cores (mod $S_4 \times S_4^4$). Exact verification over all 108 unary-definable four-state tree domains finds **0 / 371,014** cores with any triple-to-global unary gap (independently audited against synthetic 4-cycle gaps, 143/424 random non-table relation tuples with gaps, and 7,360 random 10-vertex tree cores). Consequently, any taxon-minimal 6-column 4-state minimal obstruction requires **$N \in \{11, 12\}$** taxa.
- **$r = 5$, exhaustive bound on $N \le 8$ taxa**: Exhaustive deletion-witness search over all 10,395 binary trees (4 shapes) and 3,845 five-state partitions on $N = 8$ taxa (1,602 symmetry-reduced cases, cross-checked against quartet hulls) yields $\max k = 7$. Thus any 5-state obstruction beating Shutters et al.'s $f(5) \ge 7$ requires **$N \ge 9$ taxa**.
