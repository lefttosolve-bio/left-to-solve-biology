# 36 reverse-complement constant-GC DNA pairs and an odd-half-sum mirror-pair parity proof of strict RC separation at $(18, 13, 9)$

$$
\boxed{36 \le A_4^{\mathrm{GC,RC}}(18, 13, 9) \le 74}
$$

This submission establishes a **+71.4286% lower-bound breakthrough** and a **strictly tightened pure-RC upper bound** on a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(18, 13, 9)$ of length $n = 18$, minimum Hamming distance $d = 13$, and constant GC content $w = 9$ ($n / 2$). Under the standard reverse-complement (RC) closure convention, a code of size $M$ consists of $M$ canonical representatives $C$ whose full closure $U = C \cup \mathrm{rc}(C)$ contains $2M$ distinct DNA words satisfying $d_H(x, y) \ge 13$ for all distinct $x, y \in U$ (including $d_H(x, \mathrm{rc}(x)) \ge 13$ for every $x \in C$).

The explicit lower-bound witness is a **100% pure-algebraic 2-seed transposed-$\mathrm{AG}(2, 3)$ code** under $G_{18} = (\mathbb{Z}_3 \times \mathbb{Z}_3) \times \mathbb{Z}_2(\mathrm{sw}_3)$ containing **$36$ sorted canonical 18-letter DNA representatives** ($72$ distinct words in $U = C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $9$, zero self-RC fixed points, **constant self-RC Hamming distance $d_H(x, \mathrm{rc}(x)) = 14$** on all $36$ pairs (with association-scheme states $\{(5, 4, 0): 24,\; (5, 0, 4): 24,\; (5, 2, 2): 24\}$ on $U$), exact minimum pairwise Hamming distance $13$ across all $\binom{72}{2} = 2{,}556$ unordered pairs (attaining only the four distances $\{13, 14, 15, 18\}$ with enumerator $\{13: 1{,}512,\; 14: 648,\; 15: 288,\; 18: 108\}$, matching sibling ordinary constant-GC PR `#751 (mrcoven94-68)` in full closure size $72$ and distance distribution), exact global base balance `{'A': 324, 'C': 324, 'G': 324, 'T': 324}`, exact uniform per-position base balance (`18` each of `A, C, G, T` at every coordinate $0 \le i \le 17$), reversal invariance ($\mathrm{rev}(U) = U$), and **100% ambient maximality** across all $\binom{18}{9} = 48{,}620$ weight-$9$ GC masks ($12{,}756{,}336{,}640$ words of $S(18, 9)$). It beats every published benchmark by **$+71.4286\%$** with **zero open PRs on $A_4^{\mathrm{GC,RC}}(18, 13, 9)$**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(18, 13, 9)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2005/2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 21 | +15 | +71.4286% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 21 | +15 | +71.4286% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 21 | +15 | +71.4286% |
| [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) (covers $n \le 16$ only) | — | — | Untouched ($n = 18$) |

The upper bound **$A_4^{\mathrm{GC,RC}}(18, 13, 9) \le 74$** achieves **strict pure-RC separation** below all three ceilings:
- the raw $S(18, 9)$ Delsarte association-scheme LP ceiling ($\lfloor 196.4444 / 2 \rfloor = 98$, **$-24$ RC pairs**),
- the $S(18, 9)$ clique-$3$ ordinary constant-GC baseline ($\lfloor 188 / 2 \rfloor = 94$, **$-20$ RC pairs**), and
- the halved state-of-the-art ordinary constant-GC ceiling from sibling PR `#751 (mrcoven94-68)` ($A_4^{\mathrm{GC}}(18, 13, 9) \in [72, 150]$, halved ceiling $\lfloor 150 / 2 \rfloor = 75$, **$-1$ RC pair**—and note that even the full $384$-mode continuous $S(18, 9)$ RC LP with all $33$ Pareto distant-neighbor cuts, Watson–Crick mirror bounds, and GC-mask mirror bounds remains feasible at $M = 75$!).

Most remarkably, the entire upper-bound proof requires **zero LP solvers, zero Hahn or Krawtchouk polynomials, zero association-scheme machinery, zero divisions (`/`), and zero floating-point numbers**: it combines:
1. a **primitive cleared-denominator 8-feature pure-integer Gram sum-of-squares Master Identity** ($\gcd = 1$, verified directly across all $385$ orbit representatives of $S(18, 9)^2$, and concretely to exact equality $\mathrm{LHS} = \mathrm{RHS} = 1{,}090{,}437{,}120$ on our $72$-word witness),
2. a **self-contained pure-integer proof of the unconditional local distant-neighbor bound $5a_x + 2b_x \le 62$** (weighted center + non-center bin collision plus the two-line polynomial $(2u + v - 8)(u + v - 5) \ge 0$ on $\{0, \dots, 11\} \times \{0, \dots, 4\}$ refuting the lone remaining pair $(11, 4)$ by $-4 < 0$),
3. the **$36$ even Watson–Crick mirror-pair buckets** and the even self-RC distance bonus at $d_{\mathrm{self}} = 14$ (which alone refutes $M = 76$ by $+19{,}148{,}800 > 0$ across all $3{,}003$ self-RC profiles without any parity term), and
4. the **Odd-Half-Sum Mirror-Pair Parity Theorem** at $M = 75$ ($m = 150$): since $\mathrm{rc}$ forces $g_{17-p} = g_p$ on all $9$ mirror pairs and $2\sum_{p=0}^8 g_p = 150 \cdot 9 = 1{,}350$, the half-sum $\sum_{p=0}^8 g_p = 675$ is **odd**, forcing at least one mirror pair $\{p^*, 17 - p^*\}$ to have odd GC count and odd AT count, hence $F_1 \ge 2$, $F_2 \ge 2$, and $3{,}264(F_1 + F_2) \ge 13{,}056$—refuting **all $2{,}926$ self-RC profiles $(n_0, n_1, n_2)$ at $M = 75$** with exact tightest strict integer margin **$+6{,}528 > 0$** ($4{,}414{,}638{,}336 > 4{,}414{,}631{,}808$ at $(0, 6, 69)$, $S_{\mathrm{wc}} = 288$).

Together, the certified interval $[36, 74]$ closes **$50.65\%$** of the classic literature gap ($[21, 98] \to [36, 74]$, width $77 \to 38$) and **$29.63\%$** of the `#751`-halved gap ($[21, 75] \to [36, 74]$, width $54 \to 38$).

---

## Scope, uniqueness, and cell selection

All `171` live open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#1051` (including `#1051 (mrcoven94-162)` on $A_4^{\mathrm{GC,RC}}(20, 15, 10) \in [20, 37]$, `#1032 (mrcoven94-161)` on $A_4^{\mathrm{GC,RC}}(14, 9, 7)$, `#1015 (mrcoven94-160)` on $A_4^{\mathrm{GC,RC}}(16, 12, 8)$, `#997 (mrcoven94-159)` on $A_4^{\mathrm{GC,RC}}(17, 11, 8)$, and sibling ordinary constant-GC PR `#751 (mrcoven94-68)` on $A_4^{\mathrm{GC}}(18, 13, 9) \in [72, 150]$) were audited live: **zero open PRs** touch $A_4^{\mathrm{GC,RC}}(18, 13, 9)$. Meanwhile `owhs/DNA_GC_codes_2026` covers lengths $n \le 16$ only, leaving all $n = 18$ RC table entries untouched since Aboluion–Smith–Perkins (2012) and Limbachiya–Rao–Gupta (2016) (`21`).

---

## Lower-bound construction: 2-seed transposed-$\mathrm{AG}(2, 3)$ algebraic RC code

### 1. Explicit 2-seed generator and dihedral $\mathrm{rc}$-normalizing group
Partition the $18$ coordinate positions into a left $3 \times 3$ affine plane $\mathrm{AG}(2, 3)$ indexed by $3r + c \in \{0, \dots, 8\}$ and its mirror right $3 \times 3$ grid indexed by $17 - (3r + c) \in \{17, \dots, 9\}$ ($r, c \in \mathbb{Z}_3$). Using the transpose involution $A = \bigl(\begin{smallmatrix}0 & 1\\ 1 & 0\end{smallmatrix}\bigr) \in \mathrm{GL}(2, 3)$ ($A^2 = I_2$), define two families of automorphisms of $S(18, 9)$:
- **Transposed $\mathrm{AG}(2, 3)$ translations $T_{(p, q)}$** ($(p, q) \in \mathbb{Z}_3^2$, order $9$): shift the left $3 \times 3$ grid by $(p, q) \pmod 3$ and the mirror right $3 \times 3$ grid by $(q, p) \pmod 3$:
  $$
  (T_{(p, q)} x)_{3((r + p) \bmod 3) + ((c + q) \bmod 3)} = x_{3r + c}, \qquad
  (T_{(p, q)} x)_{17 - (3((r + q) \bmod 3) + ((c + p) \bmod 3))} = x_{17 - (3r + c)}.
  $$
  Because $A^2 = I_2$, reverse-complement $\mathrm{rc}(x)_k = \overline{x_{17 - k}}$ satisfies the exact **dihedral normalization relation**
  $$
  \mathrm{rc} \circ T_{(p, q)} \;=\; T_{(q, p)} \circ \mathrm{rc} \qquad \forall\,(p, q) \in \mathbb{Z}_3^2,
  $$
  avoiding the identity-pairing minimum-distance obstruction while still normalizing the $\mathbb{Z}_3^2$ subgroup inside $\mathrm{Aut}(S(18, 9))$.
- **Watson–Crick base complement $\tau = \mathrm{sw}_3$** (order $2$): $\mathrm{A} \leftrightarrow \mathrm{T}$, $\mathrm{C} \leftrightarrow \mathrm{G}$ at every coordinate. Clearly $\tau$ preserves GC weight $9$ and commutes with every $T_{(p, q)}$ and with $\mathrm{rc}$.

Together $G_{18} = \langle T_{(1,0)}, T_{(0,1)}, \tau \rangle \cong (\mathbb{Z}_3 \times \mathbb{Z}_3) \times \mathbb{Z}_2$ (order $18$) acts on RC pairs $\{w, \mathrm{rc}(w)\}$, and $\widetilde{G}_{18} = \langle G_{18}, \mathrm{rc} \rangle$ (order $36$) acts on $S(18, 9)$. Taking the disjoint union of the two size-18 $G_{18}$-orbits of the lex-smallest canonical seeds:
- $s_1 = \text{\texttt{AAGATTTGGGTGAAGGCC}}$ ($18$ RC pairs $= 36$ DNA words),
- $s_2 = \text{\texttt{AAGGACGCCTAAGATCAC}}$ ($18$ RC pairs $= 36$ DNA words),

yields **$36$ sorted canonical ASCII representatives** ($w < \mathrm{rc}(w)$) and **$72$ distinct DNA words** in $U = C \cup \mathrm{rc}(C)$ with $\widetilde{G}_{18}$-invariance, reversal invariance ($\mathrm{rev}(U) = U$, since $\mathrm{rev} = \tau \circ \mathrm{rc}$), exact constant self-RC Hamming distance $d_H(x, \mathrm{rc}(x)) = 14$ (self-RC association-scheme states $\{(5, 4, 0): 24,\; (5, 0, 4): 24,\; (5, 2, 2): 24\}$ on $U$, $G_{\mathrm{mir}} = 144$, $W_{\mathrm{GC}} = 72$, $W_{\mathrm{AT}} = 72$), exact global base balance (`324` each of `A, C, G, T`), exact uniform per-position base balance (`18` each of `A, C, G, T` at all $18$ positions), and $36$ distinct weight-$9$ GC masks ($2$ words per mask). Furthermore, an exhaustive external C++20 branch-and-bound audit over all $\binom{18}{9} = 48{,}620$ weight-$9$ GC masks (`20,171,814` nodes in `1.13 s`) verified that **zero** words among all $12{,}756{,}336{,}640$ words of $S(18, 9)$ lie at Hamming distance $\ge 13$ from $U_{72}$—our $M = 36$ RC code is **100% ambient-maximal**.

### 2. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{72}{2} = 2{,}556$ unordered pairs in $U = C \cup \mathrm{rc}(C)$, all $36$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{36}{2} = 630$ unordered rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (satisfying $2\,h_{\mathrm{rr}}(d) + 2\,h_{\mathrm{rrc}}(d) + h_{\mathrm{self}}(d) = h_{\mathrm{all}}(d)$ for every $d$):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{36}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs $\binom{36}{2}$ | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–12 | 0 | 0 | 0 | 0 |
| 13 | 0 | 386 | 370 | 1,512 |
| 14 | 36 | 162 | 144 | 648 |
| 15 | 0 | 64 | 80 | 288 |
| 16–17 | 0 | 0 | 0 | 0 |
| 18 | 0 | 18 | 36 | 108 |
| **Total** | **36** | **630** | **630** | **2,556** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $36$ sorted canonical representatives: `a36a2471b785d339b9393cadcf4252d911ae85f93252a7775087926ca6e094be`
- $72$ sorted words of $C \cup \mathrm{rc}(C)$: `50d690c7b006a1107a32521d6c115ffebefa189ba6400722f9ab70830d9bbc95`

---

## Upper-bound proof: Cleared-Denominator 8-Feature Gram SOS Master Identity + Odd-Half-Sum Mirror-Pair Parity Theorem ($A_4^{\mathrm{GC,RC}}(18, 13, 9) \le 74$)

Let $S(18, 9) \subset \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}^{18}$ be the set of all $\binom{18}{9} 2^{18} = 12{,}756{,}336{,}640$ DNA words of length $18$ and GC weight $9$, and let $U \subseteq S(18, 9)$ be **any** subset of size $m = |U|$.

### 1. Eight elementary integer feature maps and the Pointwise Identity
Define three single-letter integer indicators on $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$:
- $\phi(\mathrm{C}) = 1$, $\phi(\mathrm{G}) = -1$, $\phi(\mathrm{A}) = \phi(\mathrm{T}) = 0$;
- $\psi(\mathrm{A}) = 1$, $\psi(\mathrm{T}) = -1$, $\psi(\mathrm{C}) = \psi(\mathrm{G}) = 0$;
- $\gamma(\mathrm{C}) = \gamma(\mathrm{G}) = 1$, $\gamma(\mathrm{A}) = \gamma(\mathrm{T}) = 0$, and $z(\alpha) = 2\gamma(\alpha) - 1 \in \{+1, -1\}$.

For each word $x \in S(18, 9)$, define eight integer feature vectors $\Phi_1(x), \dots, \Phi_8(x)$:
1. $\Phi_1(x) = (\phi(x_i))_{0 \le i < 18} \in \mathbb{Z}^{18}$, weight $w_1 = 3{,}264$;
2. $\Phi_2(x) = (\psi(x_i))_{0 \le i < 18} \in \mathbb{Z}^{18}$, weight $w_2 = 3{,}264$;
3. $\Phi_3(x) = (17\,z(x_i)z(x_k) + 1)_{0 \le i < k < 18} \in \mathbb{Z}^{153}$, weight $w_3 = 11$;
4. $\Phi_4(x) = (\phi(x_i)(17\gamma(x_k) - 8))_{i \ne k} \in \mathbb{Z}^{306}$, weight $w_4 = 88$;
5. $\Phi_5(x) = (\psi(x_i)(17(1 - \gamma(x_k)) - 8))_{i \ne k} \in \mathbb{Z}^{306}$, weight $w_5 = 88$;
6. $\Phi_6(x) = (\phi(x_i)\psi(x_k))_{i \ne k} \in \mathbb{Z}^{306}$, weight $w_6 = 18{,}496$;
7. $\Phi_7(x) = (\phi(x_i)\phi(x_k))_{0 \le i < k < 18} \in \mathbb{Z}^{153}$, weight $w_7 = 6{,}936$;
8. $\Phi_8(x) = (\psi(x_i)\psi(x_k))_{0 \le i < k < 18} \in \mathbb{Z}^{153}$, weight $w_8 = 6{,}936$.

The positive integer kernel $P(x, y) := \sum_{s=1}^{8} w_s\,\langle \Phi_s(x), \Phi_s(y) \rangle$ is **manifestly positive semidefinite** on $S(18, 9)$: for every $U \subseteq S(18, 9)$,
$$
\sum_{x, y \in U} P(x, y) \;=\; \sum_{s=1}^{8} w_s\,F_s(U) \;\ge\; 0, \qquad F_s(U) := \left\|\sum_{x \in U} \Phi_s(x)\right\|_2^2 \in \mathbb{Z}_{\ge 0}.
$$
Each $\langle \Phi_s(x), \Phi_s(y) \rangle$ is invariant under coordinate permutations and independent coordinate-wise swaps $\mathrm{C} \leftrightarrow \mathrm{G}$ and $\mathrm{A} \leftrightarrow \mathrm{T}$, which act transitively on pairs $(x, y) \in S(18, 9)^2$ with given association-scheme state $(r, j, t)$ ($0 \le r \le 9$, $0 \le j, t \le 9 - r$; $a_{\mathrm{GC}} = 9 - r - j$, $a_{\mathrm{AT}} = 9 - r - t$, $d_H(x, y) = 2r + j + t$). Direct exact integer evaluation across all **$385$ orbit representatives** (with $\gcd(3264, 3264, 11, 88, 88, 18496, 6936, 6936, 46240, 114784, 36992) = 1$) proves the **Pointwise Identity** for all $(x, y) \in S(18, 9)^2$:
$$
P(x, y) + 46{,}240\left(\binom{a_{\mathrm{GC}}(x, y)}{2} + \binom{a_{\mathrm{AT}}(x, y)}{2}\right) \;=\; 114{,}784 + 36{,}992\,(d_H(x, y) - 13)(d_H(x, y) - 16),
$$
with diagonal value $P(x, x) = 4{,}479{,}840$ at $(r, j, t) = (0, 0, 0)$.

Consider all $1{,}224 = 2\binom{18}{2}\cdot 4$ two-coordinate homogeneous-pair buckets $b = (i, k, \alpha, \beta)$ ($0 \le i < k < 18$, $\gamma(\alpha) = \gamma(\beta)$), with occupancy $c_b = |\{x \in U : x_i = \alpha,\, x_k = \beta\}|$. Each word hits $2\binom{9}{2} = 72$ buckets, so $\sum_{b=1}^{1224} c_b = 72m$, and summing the Pointwise Identity over **all $m^2$ ordered pairs** $(x, y) \in U \times U$ yields the **Exact Master Identity**:
$$
\sum_{s=1}^{8} w_s\,F_s(U) \;+\; 46{,}240 \sum_{b=1}^{1224} c_b^2 \;=\; 114{,}784\,m^2 \;+\; 36{,}992 \sum_{x, y \in U} (d_H(x, y) - 13)(d_H(x, y) - 16).
$$
(Concretely, on our $72$-word witness $U_{72}$, `run.py` verifies $F_1 = F_2 = F_4 = F_5 = F_6 = 0$, $F_3 = 2{,}036{,}736$, $F_7 = F_8 = 1{,}152$, $\mathrm{SOS} = 38{,}384{,}640$, $\sum_{b=1}^{1224} c_b^2 = 22{,}752$, and $\mathrm{LHS} = 38{,}384{,}640 + 46{,}240 \cdot 22{,}752 = 1{,}090{,}437{,}120 = \mathrm{RHS}$.)

### 2. Unconditional pure-integer local distant-neighbor bound $5a_x + 2b_x \le 62$
Fix any code $U \subset \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}^{18}$ with $d_H \ge 13$ and any center word $x \in U$. Let $A_x = \{y \in U : d_H(x, y) = 18\}$ ($a = |A_x|$) and $B_x = \{y \in U : d_H(x, y) = 17\}$ ($b = |B_x|$). For each of the $54$ non-center bins $(i, \alpha)$ ($\alpha \ne x_i$), let $u_k, v_k \in \mathbb{Z}_{\ge 0}$ be the counts of words from $A_x$ and $B_x$ hitting bin $k$, and for each of the $18$ center bins $(i, x_i)$, let $e_j \in \mathbb{Z}_{\ge 0}$ be the count from $B_x$ (no word in $A_x$ hits a center bin). Then $\sum u_k = 18a$, $\sum v_k = 17b$, $\sum e_j = b$, and since distinct words agree in at most $18 - 13 = 5$ coordinates:
$$
\sum_{k=1}^{54} u_k^2 \le 5a^2 + 13a, \qquad
\sum_{k=1}^{54} v_k^2 + \sum_{j=1}^{18} e_j^2 \le 5b^2 + 13b, \qquad
\sum_{k=1}^{54} u_k v_k \le 5ab.
$$
Let $\mathrm{min\_sq\_int}(S, B) = r(q + 1)^2 + (B - r)q^2$ ($S = qB + r$, $0 \le r < B$) be the exact minimum sum of squares of $B$ integers summing to $S$. For any integers $s, t \ge 0$, combining $\sum (su_k + tv_k)^2 \ge \mathrm{min\_sq\_int}(18sa + 17tb, 54)$ and $\sum (te_j)^2 \ge t^2\,\mathrm{min\_sq\_int}(b, 18)$ yields the **Weighted Bin Collision Inequality**:
$$
\mathrm{min\_sq\_int}(18sa + 17tb, 54) + t^2\,\mathrm{min\_sq\_int}(b, 18) \;\le\; s^2(5a^2 + 13a) + 10st\,ab + t^2(5b^2 + 13b).
$$
- **Tail $a \ge 13$**: $(s, t) = (1, 0)$ gives $6a^2 > 5a^2 + 13a$ for all $a \ge 14$, and at $a = 13$ gives $1{,}026 > 1{,}014$ (margin $+12$).
- **Tail $b \ge 31$**: $(s, t) = (0, 1)$ gives $(146/27)b^2 > 5b^2 + 13b \iff 11b > 351$ for all $b \ge 32$ ($11 \cdot 32 = 352$), and at $b = 31$ gives $5{,}210 > 5{,}208$ (margin $+2$).
- **Box $[0, 12] \times [0, 30]$ with $5a + 2b \ge 63$**: `run.py` checks all $186$ pairs directly using $(s, t) \in \{(1, 1), (2, 1), (3, 2)\}$ (`185` refuted, leaving **only $(11, 4)$**).
- **Lone exception $(a, b) = (11, 4)$**: For every $(u, v) \in \{0, \dots, 11\} \times \{0, \dots, 4\}$, the polynomial $(2u + v - 8)(u + v - 5) \ge 0$ (checked on all $60$ grid points; indeed if $u + v \le 4$ both factors are $\le 0$, and if $u + v \ge 6$ with $v \le 4$ then $u \ge 2$ so $2u + v \ge 8$ and both factors are $\ge 0$). Yet summing over all $54$ non-center bins using $\sum u_k^2 \le 748$, $\sum u_k v_k \le 220$, and $\sum v_k^2 \le 5(16) + 52 - 4 = 128$ gives
  $$
  0 \;\le\; \sum_{k=1}^{54} (2u_k + v_k - 8)(u_k + v_k - 5) \;\le\; 2(748) + 3(220) + 128 - 18(198) - 13(68) + 40(54) \;=\; -4 \;<\; 0.
  $$
Hence **$5a_x + 2b_x \le 62$** holds unconditionally for every $x \in U$.

### 3. Odd-Half-Sum Mirror-Pair Parity Theorem + 36 Even WC Mirror Buckets at $M = 75$ ($m = 150$) $\implies A_4^{\mathrm{GC,RC}}(18, 13, 9) \le 74$
Suppose $U = C \cup \mathrm{rc}(C) \subset S(18, 9)$ is an RC-closed DNA code of size $m = 2M = 150$ ($M = 75$ RC pairs) with $d_H \ge 13$.

1. **Odd-Half-Sum Mirror-Pair Parity Theorem**: For each coordinate $i \in \{0, \dots, 17\}$, let $g_i = c_{i,\mathrm{C}} + c_{i,\mathrm{G}}$ and $a_i = c_{i,\mathrm{A}} + c_{i,\mathrm{T}} = 150 - g_i$. Because $\mathrm{rc}$ maps position $p$ to $17 - p$ while swapping $\mathrm{C} \leftrightarrow \mathrm{G}$ and $\mathrm{A} \leftrightarrow \mathrm{T}$, every mirror pair $p \in \{0, \dots, 8\}$ satisfies
   $$
   g_{17 - p} = g_p, \qquad c_{17 - p, \mathrm{C}} - c_{17 - p, \mathrm{G}} = -(c_{p, \mathrm{C}} - c_{p, \mathrm{G}}), \qquad c_{17 - p, \mathrm{A}} - c_{17 - p, \mathrm{T}} = -(c_{p, \mathrm{A}} - c_{p, \mathrm{T}}).
   $$
   Summing $g_i$ over all $18$ coordinates gives $2\sum_{p=0}^{8} g_p = \sum_{i=0}^{17} g_i = 150 \cdot 9 = 1{,}350$, hence
   $$
   \sum_{p=0}^{8} g_p \;=\; 675 \;\equiv\; 1 \pmod 2.
   $$
   Therefore **at least one** mirror pair $p^* \in \{0, \dots, 8\}$ has $g_{p^*} = g_{17 - p^*}$ odd and $a_{p^*} = a_{17 - p^*} = 150 - g_{p^*}$ odd! At both $p^*$ and $17 - p^*$, the differences $c_{i,\mathrm{C}} - c_{i,\mathrm{G}}$ and $c_{i,\mathrm{A}} - c_{i,\mathrm{T}}$ are odd integers, so each square is $\ge 1$:
   $$
   F_1(U) \ge 2, \qquad F_2(U) \ge 2 \quad\Longrightarrow\quad \sum_{s=1}^{8} w_s\,F_s(U) \;\ge\; 3{,}264\,(2 + 2) \;=\; 13{,}056.
   $$

2. **36 Even WC Mirror Buckets and Self-RC Distance Profile $(n_0, n_1, n_2)$**: For every $x \in U$, $d_H(x, \mathrm{rc}(x)) = 18 - 2s(x)$ is even and $\ge 13$, where $s(x) \in \{0, 1, 2\}$ counts Watson–Crick complementary mirror pairs $\{p, 17 - p\}$. Let $n_0, n_1, n_2$ ($n_0 + n_1 + n_2 = 75$) be the numbers of RC pairs with $s(x) = 0, 1, 2$ ($d_{\mathrm{self}} = 18, 16, 14$). The **$36$ Watson–Crick mirror buckets** $\mathcal{B}_{\mathrm{WC}} = \{(p, 17 - p, \alpha, \overline{\alpha}) : 0 \le p \le 8\}$ are fixed setwise by the fixed-point-free involution $\mathrm{rc}$, so every $c_b$ ($b \in \mathcal{B}_{\mathrm{WC}}$) is **even**, with total occupancy $S_{\mathrm{wc}} = \sum_{b \in \mathcal{B}_{\mathrm{WC}}} c_b = 2n_1 + 4n_2$, leaving $72m - S_{\mathrm{wc}} = 10{,}800 - S_{\mathrm{wc}}$ across the remaining $1{,}188$ buckets. Thus
   $$
   \mathrm{LHS} \;\ge\; 13{,}056 + 46{,}240\Bigl(\mathrm{min\_sq\_even}(S_{\mathrm{wc}}, 36) + \mathrm{min\_sq\_int}(10{,}800 - S_{\mathrm{wc}}, 1{,}188)\Bigr).
   $$

3. **Upper bound on RHS and exhaustive contradiction over all $2{,}926$ profiles**: Partitioning $U \times U$ into diagonal pairs ($+208m$), ordered self-RC pairs at $d_{\mathrm{self}} = 14$ ($2n_2$ pairs each contributing $(14 - 13)(14 - 16) = -2$, total $-4n_2$), remaining distinct pairs at $h \in \{13, 14, 15, 16\}$ (all $\le 0$), and all pairs at $h \in \{17, 18\}$ (counted by $10a_x + 4b_x = 2(5a_x + 2b_x) \le 124$ per word $x$, noting $a_x$ already includes $\mathrm{rc}(x)$ whenever $d_{\mathrm{self}} = 18$):
   $$
   \mathrm{RHS} \;\le\; 114{,}784\,m^2 + 36{,}992\bigl((208 + 124)m - 4n_2\bigr).
   $$
   `run.py` exhaustively evaluates $\mathrm{LHS}_{\min} - \mathrm{RHS}_{\max}$ across all $\binom{75 + 2}{2} = 2{,}926$ profiles $(n_0, n_1, n_2)$: **every single profile is strictly positive**, with unique tightest margin
   $$
   \mathrm{LHS}_{\min} - \mathrm{RHS}_{\max} \;=\; 4{,}414{,}638{,}336 - 4{,}414{,}631{,}808 \;=\; +6{,}528 \;>\; 0
   $$
   at $(n_0, n_1, n_2) = (0, 6, 69)$, $S_{\mathrm{wc}} = 288$! *(Without the parity term, $M = 76$ is already refuted across all $3{,}003$ profiles by $+19{,}148{,}800 > 0$, while $M = 75$ fell short by $-6{,}528$; the Odd-Half-Sum Mirror-Pair Parity lower bound $+13{,}056$ flips $-6{,}528$ to $+6{,}528 > 0$!)*

Thus no $75$-pair RC code exists. Deleting $M - 75$ RC pairs from any $M \ge 75$ RC code yields a $75$-pair RC code; by hereditary monotonicity, **$A_4^{\mathrm{GC,RC}}(18, 13, 9) \le 74$**. $\blacksquare$

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $36$ sorted canonical 18-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus the 2-seed transposed-$\mathrm{AG}(2, 3)$ algebraic construction, distance histograms, SHA-256 digests, and the complete 8-feature Master Identity, local bound $5a_x + 2b_x \le 62$, and Odd-Half-Sum Mirror-Pair Parity certificate. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["36", "74"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["36", "74"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 36 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 72
assert all(len(w) == 18 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 9 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) == 14 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(72) for j in range(i + 1, 72)) == 13
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "a36a2471b785d339b9393cadcf4252d911ae85f93252a7775087926ca6e094be"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "50d690c7b006a1107a32521d6c115ffebefa189ba6400722f9ab70830d9bbc95"

id_c = rep["master_identity_certificate"]
loc = rep["local_bound_certificate"]
ub = rep["upper_bound_certificate"]
assert id_c["orbit_states_verified"] == 385 and id_c["witness_U72_lhs_eq_rhs"] == 1090437120
assert loc["lone_exception_pair"] == [11, 4] and loc["exception_11_4_sum_upper_bound"] == -4
assert ub["odd_half_gc_sum"] == 675 and ub["parity_sos_lower_bound"] == 13056
assert ub["profiles_checked_M75"] == 2926 and ub["tightest_strict_margin_M75"] == 6528
assert ub["refuted_M"] == 75 and ub["upper_bound_rc_pairs"] == 74
print("Verified 36 <= A_4^{GC,RC}(18, 13, 9) <= 74")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `0.7471 s` (Run 1) and `0.3939 s` (Run 2); in-container Python 3.12 runtime `0.1510 s` (`<= 10 s`).
- **Peak RSS**: `17,280 KiB` (`16.88 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `3,446` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs (SHA-256 `8743941a5d278be3fa2c20f00531e93ae2a83dc39b3bd928323fc4bc4a950f73`), final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness audit (`36` reps, `72` closure words, `2,556` pairs, `min_d = 13`, constant `self_d = 14`, transposed-$\mathrm{AG}(2, 3)$ dihedral normalization `rc * T_(p,q) == T_(q,p) * rc`, `sw_3` and `rev` invariance, uniform `18`/pos base balance, and direct C++20 Master Identity equality `SOS = 38,384,640`, `sum_cb2 = 22,752`, `LHS = RHS = 1,090,437,120`), exhaustive C++20 ambient maximality audit across all `48,620` weight-9 GC masks (`0` extending words among `12,756,336,640` words of $S(18, 9)$), external `shasum -a 256` digest match, static Python AST audit (`0` floats/complex, `0` `ast.Div`, only `{hashlib, json, math}`), independent zero-formula-reuse UB audit (explicit PSD eigenvalue check across `25` random 60×60 Gram matrices with `min_eig = +1.862e+06`, empirical check of the Odd-Half-Sum Mirror-Pair Parity bound across `50` random `m = 150` RC-closed subsets, exact `fractions.Fraction` spherical zonal decomposition across all `385` $S(18, 9)$ irreps yielding 8 strictly positive integer modes `[484704, 3264, 107712, 6936, 3264, 107712, 18496, 6936]` and zero residual, and independent raw $S(18, 9)$ Delsarte LP confirmation `196.444444`), programmatic README numeric cross-check, and verbatim README snippet execution under `-I -B -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it builds on the prior `dna-codes-constant-gc-content` submissions `#1051 (mrcoven94-162, A_4^{GC,RC}(20, 15, 10) = [20, 37])`, `#1032 (mrcoven94-161, A_4^{GC,RC}(14, 9, 7) = [56, 274])`, `#1015 (mrcoven94-160, A_4^{GC,RC}(16, 12, 8) = [28, 29])`, `#997 (mrcoven94-159, A_4^{GC,RC}(17, 11, 8) = [91, 450])`, `#984 (mrcoven94-158, A_4^{GC,RC}(13, 8, 6) = [79, 383])`, `#979 (mrcoven94-157, A_4^{GC,RC}(12, 9, 6) = [14, 21])`, sibling ordinary constant-GC submission `#751 (mrcoven94-68, A_4^{GC}(18, 13, 9) = [72, 150])`, `#956 (mrcoven94-156)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
