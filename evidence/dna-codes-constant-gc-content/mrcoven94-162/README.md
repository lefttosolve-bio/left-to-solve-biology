# 20 reverse-complement constant-GC DNA pairs and an elementary 7-feature Gram sum-of-squares proof of strict RC separation at $(20, 15, 10)$

$$
\boxed{20 \le A_4^{\mathrm{GC,RC}}(20, 15, 10) \le 37}
$$

This submission establishes a **+33.3333% lower-bound breakthrough** and a **strictly tightened pure-RC upper bound** on a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(20, 15, 10)$ of length $n = 20$, minimum Hamming distance $d = 15$, and constant GC content $w = 10$ ($n / 2$). Under the standard reverse-complement (RC) closure convention, a code of size $M$ consists of $M$ canonical representatives $C$ whose full closure $U = C \cup \mathrm{rc}(C)$ contains $2M$ distinct DNA words satisfying $d_H(x, y) \ge 15$ for all distinct $x, y \in U$ (including $d_H(x, \mathrm{rc}(x)) \ge 15$ for every $x \in C$).

The explicit lower-bound witness is a **100% pure-algebraic 2-seed $\mathbb{Z}_5 \times \mathbb{Z}_2(\mathrm{sw}_3)$ code** containing **$20$ sorted canonical 20-letter DNA representatives** ($40$ distinct words in $U = C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $10$, zero self-RC fixed points, **constant self-RC association-scheme state $(r, j, t) = (6, 2, 2)$** ($d_H(x, \mathrm{rc}(x)) = 16$ for every word in $U$), exact minimum pairwise Hamming distance $15$ across all $\binom{40}{2} = 780$ unordered pairs (attaining only the four distances $\{15, 16, 17, 20\}$), exact global base balance `{'A': 200, 'C': 200, 'G': 200, 'T': 200}`, and exact uniform per-position base balance (`10` each of `A, C, G, T` at every coordinate $0 \le i \le 19$). It beats every published benchmark by **$+33.3333\%$** with **zero open PRs on $A_4^{\mathrm{GC,RC}}(20, 15, 10)$**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(20, 15, 10)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2005/2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 15 | +5 | +33.3333% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 15 | +5 | +33.3333% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 15 | +5 | +33.3333% |
| [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) (covers $n \le 16$ only) | — | — | Untouched ($n = 20$) |

The upper bound **$A_4^{\mathrm{GC,RC}}(20, 15, 10) \le 37$** achieves **strict pure-RC separation** below both:
- the raw $S(20, 10)$ Delsarte association-scheme LP ceiling ($\lfloor 78.6207 / 2 \rfloor = 39$, **$-2$ RC pairs**), and
- the halved ordinary constant-GC ceiling from sibling PR `#774 (mrcoven94-85)` ($A_4^{\mathrm{GC}}(20, 15, 10) \in [53, 76]$, halved ceiling $\lfloor 76 / 2 \rfloor = 38$, **$-1$ RC pair**—and note that even combining all $505$ $S(20, 10)$ PSD modes, all $34$ degree-$\le 3$ occupancy cells, and self-RC state parity without the Watson–Crick mirror-pair obstruction still leaves $M = 38$ ($m = 76$) feasible!).

Most remarkably, the entire upper-bound proof requires **zero LP solvers, zero Hahn or Krawtchouk polynomials, zero association-scheme machinery, zero divisions, and zero floating-point numbers**: it reduces to a **single elementary 7-feature pure-integer Gram sum-of-squares Master Identity** (verified directly across all $506$ orbit types of $S(20, 10)^2$, and concretely to exact equality $\mathrm{LHS} = \mathrm{RHS} = 27{,}360{,}000$ on our $40$-word witness) that simultaneously:
1. independently re-proves $A_4^{\mathrm{GC}}(20, 15, 10) \le 76$ in one line ($\mathrm{RHS}(77) = -394{,}440 < 0$), and
2. refutes $M = 38$ ($m = 76$) RC pairs via the **RC Mirror-Pair Obstruction** on the $40$ Watson–Crick mirror buckets (yielding an unconditional lower bound $\mathrm{LHS} \ge 508{,}288 > 0 = \mathrm{RHS}(76)$, and $2{,}310{,}400 > 0$ via zero-sum rigidity).

Together, the certified interval $[20, 37]$ closes **$29.17\%$** of the classic literature gap ($[15, 39] \to [20, 37]$) and **$26.09\%$** of the `#774`-halved gap ($[15, 38] \to [20, 37]$).

---

## Scope, uniqueness, and cell selection

All `170` live open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#1032` (including `#1032 (mrcoven94-161)` on $A_4^{\mathrm{GC,RC}}(14, 9, 7)$, `#1015 (mrcoven94-160)` on $A_4^{\mathrm{GC,RC}}(16, 12, 8)$, `#997 (mrcoven94-159)` on $A_4^{\mathrm{GC,RC}}(17, 11, 8)$, and sibling ordinary constant-GC PR `#774 (mrcoven94-85)` on $A_4^{\mathrm{GC}}(20, 15, 10) \in [53, 76]$) were audited live: **zero open PRs** touch $A_4^{\mathrm{GC,RC}}(20, 15, 10)$. Meanwhile `owhs/DNA_GC_codes_2026` covers lengths $n \le 16$ only, leaving all $n = 20$ RC table entries untouched since Aboluion–Smith–Perkins (2012) and Limbachiya–Rao–Gupta (2016) (`15`).

---

## Lower-bound construction: 2-seed $\mathbb{Z}_5 \times \mathbb{Z}_2(\mathrm{sw}_3)$ algebraic code

### 1. Explicit 2-seed generator and symmetry group
Partition the $20$ coordinate positions into the $10$ mirror pairs $\{p, 19 - p\}$ ($0 \le p \le 9$), grouped into two $5$-blocks $B_0 = \{0, 1, 2, 3, 4\}$ and $B_1 = \{5, 6, 7, 8, 9\}$. Define two automorphisms of $S(20, 10)$ that both **commute with reverse-complement** $\mathrm{rc}(x)_k = \overline{x_{19 - k}}$:
- **Blockwise mirror-pair $\mathbb{Z}_5$-shift $\sigma_5$** (order $5$): for each block $b \in \{0, 5\}$ and $0 \le i < 5$, set $u = b + i$ and $v = b + ((i + 1) \bmod 5)$, and define $(\sigma_5 x)_v = x_u$ and $(\sigma_5 x)_{19 - v} = x_{19 - u}$. Because $\sigma_5$ permutes mirror pairs while preserving left/right orientation inside each pair, $\sigma_5 \circ \mathrm{rc} = \mathrm{rc} \circ \sigma_5$.
- **Watson–Crick base complement $\tau = \mathrm{sw}_3$** (order $2$): $\mathrm{A} \leftrightarrow \mathrm{T}$, $\mathrm{C} \leftrightarrow \mathrm{G}$ at every coordinate. Clearly $\tau$ preserves GC weight $10$ and commutes with $\sigma_5$ and $\mathrm{rc}$.

Together $G = \langle \sigma_5, \tau \rangle \cong \mathbb{Z}_5 \times \mathbb{Z}_2$ (order $10$) acts on RC pairs $\{w, \mathrm{rc}(w)\}$, and $\widetilde{G} = \langle \sigma_5, \tau, \mathrm{rc} \rangle \cong \mathbb{Z}_5 \times \mathbb{Z}_2^2$ (order $20$) acts on $S(20, 10)$. Taking the disjoint union of the two size-10 $G$-orbits of the canonical seeds:
- $s_1 = \text{\texttt{AACTGATCGCATCTCTGGCT}}$ ($10$ RC pairs $= 20$ DNA words),
- $s_2 = \text{\texttt{ACACTTTACCTGGACCTACG}}$ ($10$ RC pairs $= 20$ DNA words),

yields **$20$ sorted canonical ASCII representatives** ($w < \mathrm{rc}(w)$) and **$40$ distinct DNA words** in $U = C \cup \mathrm{rc}(C)$ with $\widetilde{G}$-invariance, exact constant self-RC association-scheme state $(r, j, t) = (6, 2, 2)$ ($d_H(x, \mathrm{rc}(x)) = 16$, $G_{\mathrm{mir}} = 80$, $W_{\mathrm{GC}} = 40$, $W_{\mathrm{AT}} = 40$ on $U$), exact global base balance (`200` each of `A, C, G, T`), and exact uniform per-position base balance (`10` each of `A, C, G, T` at all $20$ positions).

### 2. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{40}{2} = 780$ unordered pairs in $U = C \cup \mathrm{rc}(C)$, all $20$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{20}{2} = 190$ unordered rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (satisfying $2\,h_{\mathrm{rr}}(d) + 2\,h_{\mathrm{rrc}}(d) + h_{\mathrm{self}}(d) = h_{\mathrm{all}}(d)$ for every $d$):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{20}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs $\binom{20}{2}$ | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–14 | 0 | 0 | 0 | 0 |
| 15 | 0 | 164 | 156 | 640 |
| 16 | 20 | 10 | 0 | 40 |
| 17 | 0 | 16 | 24 | 80 |
| 18–19 | 0 | 0 | 0 | 0 |
| 20 | 0 | 0 | 10 | 20 |
| **Total** | **20** | **190** | **190** | **780** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $20$ sorted canonical representatives: `7e59ec063494147c598eb4ddb6b83f1f35571bc3ec9c04a7cc6b45ffce8d4af0`
- $40$ sorted words of $C \cup \mathrm{rc}(C)$: `42c7c7c8d4d55a3df5305651435f8e9e39485e562fb3df32e072faf2c0c033f0`

---

## Upper-bound proof: Elementary 7-Feature Integer Gram Sum-of-Squares Master Identity + RC Mirror-Pair Obstruction ($A_4^{\mathrm{GC,RC}}(20, 15, 10) \le 37$)

Let $S(20, 10) \subset \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}^{20}$ be the set of all $\binom{20}{10} 2^{20} = 193{,}730{,}772{,}992$ DNA words of length $20$ and GC weight $10$, and let $U \subseteq S(20, 10)$ be **any** subset of size $m = |U|$.

### 1. Seven elementary integer feature maps
Define three single-letter integer indicators on $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$:
- $\phi(\mathrm{C}) = 1$, $\phi(\mathrm{G}) = -1$, $\phi(\mathrm{A}) = \phi(\mathrm{T}) = 0$;
- $\psi(\mathrm{A}) = 1$, $\psi(\mathrm{T}) = -1$, $\psi(\mathrm{C}) = \psi(\mathrm{G}) = 0$;
- $\gamma(\mathrm{C}) = \gamma(\mathrm{G}) = 1$, $\gamma(\mathrm{A}) = \gamma(\mathrm{T}) = 0$.

For each word $x \in S(20, 10)$, define seven integer feature vectors $\Phi_1(x), \dots, \Phi_7(x)$:
1. $\Phi_1(x) = (\phi(x_i))_{0 \le i < 20} \in \mathbb{Z}^{20}$, weight $w_1 = 912$;
2. $\Phi_2(x) = (\psi(x_i))_{0 \le i < 20} \in \mathbb{Z}^{20}$, weight $w_2 = 912$;
3. $\Phi_3(x) = (2\gamma(x_i) - 1)_{0 \le i < 20} \in \mathbb{Z}^{20}$, weight $w_3 = 361$;
4. $\Phi_4(x) = (10 \text{ if } \gamma(x_i) = \gamma(x_k) \text{ else } -9)_{0 \le i < k < 20} \in \mathbb{Z}^{190}$, weight $w_4 = 1$;
5. $\Phi_5(x) = (\phi(x_i)\cdot(10 \text{ if } \gamma(x_k) = 1 \text{ else } -9))_{i \ne k} \in \mathbb{Z}^{380}$, weight $w_5 = 2$;
6. $\Phi_6(x) = (\psi(x_i)\cdot(10 \text{ if } \gamma(x_k) = 0 \text{ else } -9))_{i \ne k} \in \mathbb{Z}^{380}$, weight $w_6 = 2$;
7. $\Phi_7(x) = (\phi(x_i)\psi(x_k))_{i \ne k} \in \mathbb{Z}^{380}$, weight $w_7 = 722$.

The primitive positive integer kernel ($\gcd(912, 912, 361, 1, 2, 2, 722) = 1$)
$$
P(x, y) \;:=\; \sum_{s=1}^{7} w_s\,\langle \Phi_s(x), \Phi_s(y) \rangle
$$
is **manifestly positive semidefinite** on $S(20, 10)$: for every $U \subseteq S(20, 10)$,
$$
\sum_{x, y \in U} P(x, y) \;=\; \sum_{s=1}^{7} w_s \left\|\sum_{x \in U} \Phi_s(x)\right\|_2^2 \;\ge\; 0.
$$
Each $\langle \Phi_s(x), \Phi_s(y) \rangle$ is invariant under coordinate permutations and independent coordinate-wise swaps $\mathrm{C} \leftrightarrow \mathrm{G}$ and $\mathrm{A} \leftrightarrow \mathrm{T}$, which act transitively on pairs $(x, y) \in S(20, 10)^2$ with given $(r, j, t)$ ($0 \le r \le 10$, $0 \le j, t \le 10 - r$; $a_{\mathrm{GC}}(x, y) = 10 - r - j$ GC matches, $a_{\mathrm{AT}}(x, y) = 10 - r - t$ AT matches, $d_H(x, y) = 2r + j + t$). Direct exact integer evaluation across all **$506$ orbit representatives** proves the **Pointwise Identity** for all $(x, y) \in S(20, 10)^2$:
$$
P(x, y) + 2{,}888\left(\binom{a_{\mathrm{GC}}(x, y)}{2} + \binom{a_{\mathrm{AT}}(x, y)}{2}\right) \;=\; 9{,}880 + 1{,}444\,(d_H(x, y) - 15)(d_H(x, y) - 20),
$$
with diagonal value $P(x, x) = 183{,}160$ at $(r, j, t) = (0, 0, 0)$.

### 2. The exact Master Identity and one-line re-proof of $A_4^{\mathrm{GC}}(20, 15, 10) \le 76$
Consider all $1{,}520 = 2\binom{20}{2} \cdot 4$ two-coordinate homogeneous-pair buckets $b = (i, k, \alpha, \beta)$ ($0 \le i < k < 20$, $\gamma(\alpha) = \gamma(\beta)$), and let $c_b = |\{x \in U : x_i = \alpha,\, x_k = \beta\}|$. Each word $x \in U$ hits $2\binom{10}{2} = 90$ buckets, so $\sum_{b=1}^{1520} c_b = 90m$, and counting ordered distinct pairs $(x, y) \in U^2$ ($x \ne y$) falling into the same bucket gives
$$
\sum_{x \ne y \in U} \left(\binom{a_{\mathrm{GC}}(x, y)}{2} + \binom{a_{\mathrm{AT}}(x, y)}{2}\right) \;=\; \sum_{b=1}^{1520} c_b(c_b - 1) \;=\; \sum_{b=1}^{1520} (c_b - 4)(c_b - 5) + 720m - 30{,}400,
$$
using $c(c - 1) = (c - 4)(c - 5) + 8c - 20$. Summing the Pointwise Identity over all ordered distinct pairs $(x, y) \in U^2$ ($x \ne y$) and substituting $\sum_{x \ne y} P(x, y) = \sum_{s=1}^7 w_s \|\sum_{x \in U} \Phi_s(x)\|_2^2 - 183{,}160m$ yields the **Exact Master Identity** for every $U \subseteq S(20, 10)$ of size $m$:
$$
\underbrace{\sum_{s=1}^{7} w_s \left\|\sum_{x \in U} \Phi_s(x)\right\|_2^2}_{\ge\, 0} \;+\; \underbrace{2{,}888 \sum_{b=1}^{1520} (c_b - 4)(c_b - 5)}_{\ge\, 0} \;+\; \underbrace{1{,}444 \sum_{x \ne y \in U} (d_H(x, y) - 15)(20 - d_H(x, y))}_{\ge\, 0\text{ if }d_{\min}(U)\,\ge\,15} \;=\; 760\,(m - 76)(13m - 1{,}520).
$$
(Concretely, on our $40$-word witness $U_{40}$, `run.py` verifies $\mathrm{SOS} = 5{,}180{,}160$, $\sum (c_b - 4)(c_b - 5) = 7{,}040$, $\sum (d_H - 15)(20 - d_H) = 1{,}280$, and $\mathrm{LHS} = 5{,}180{,}160 + 2{,}888 \cdot 7{,}040 + 1{,}444 \cdot 1{,}280 = 27{,}360{,}000 = 760(-36)(-1{,}000) = \mathrm{RHS}(40)$.)

- **Immediate corollary (independent re-proof of `#774`'s $A_4^{\mathrm{GC}}(20, 15, 10) \le 76$)**: If $U \subseteq S(20, 10)$ has $m = 77$ and $d_H(x, y) \ge 15$ for all $x \ne y$, every term on the LHS is $\ge 0$ (since $(c_b - 4)(c_b - 5) \ge 0$ for all $c_b \in \mathbb{Z}$ and $15 \le d_H(x, y) \le 20$), yet $\mathrm{RHS}(77) = 760 \cdot 1 \cdot (-519) = -394{,}440 < 0$—contradiction! By hereditary monotonicity, $A_4^{\mathrm{GC}}(20, 15, 10) \le 76$.

### 3. RC Mirror-Pair Obstruction at $M = 38$ ($m = 76$) $\implies A_4^{\mathrm{GC,RC}}(20, 15, 10) \le 37$
Now suppose $U = C \cup \mathrm{rc}(C) \subset S(20, 10)$ is an RC-closed code with $M = 38$ RC pairs ($m = 76$ words) and minimum Hamming distance $d_H \ge 15$. Then $\mathrm{RHS}(76) = 0$.

Restrict attention to the **$40$ Watson–Crick mirror buckets** $\mathcal{B}_{\mathrm{WC}} = \{(p, 19 - p, \alpha, \overline{\alpha}) : 0 \le p \le 9,\; (\alpha, \overline{\alpha}) \in \{(\mathrm{C}, \mathrm{G}), (\mathrm{G}, \mathrm{C}), (\mathrm{A}, \mathrm{T}), (\mathrm{T}, \mathrm{A})\}\}$ (a subset of the $1{,}520$ buckets). For every $x \in U$:
1. Let $s(x) \in \{0, \dots, 10\}$ be the number of mirror pairs $p \in \{0, \dots, 9\}$ where $(x_p, x_{19 - p})$ is Watson–Crick complementary. Then $x_p = \mathrm{rc}(x)_p \iff x_{19 - p} = \mathrm{rc}(x)_{19 - p} \iff (x_p, x_{19 - p})$ is Watson–Crick, so $d_H(x, \mathrm{rc}(x)) = 20 - 2s(x)$ is **even** and $\ge 15 \implies d_H(x, \mathrm{rc}(x)) \in \{16, 18, 20\} \implies s(x) \in \{0, 1, 2\}$. Moreover $\sum_{b \in \mathcal{B}_{\mathrm{WC}}} c_b = \sum_{x \in U} s(x)$.
2. Each bucket $b \in \mathcal{B}_{\mathrm{WC}}$ is fixed setwise by the fixed-point-free involution $\mathrm{rc}$ on $U$ (since $x \ne \mathrm{rc}(x)$), so its occupancy $c_b = 2k_b$ is **even**. For every integer $k \in \mathbb{Z}$,
   $$
   (2k - 4)(2k - 5) - (12 - 6k) \;=\; 4(k - 1)(k - 2) \;\ge\; 0 \quad\Longrightarrow\quad (c_b - 4)(c_b - 5) \;\ge\; 12 - 3c_b.
   $$

Dropping the non-negative Gram SOS term, the $1{,}480$ non-WC buckets, and all $76 \cdot 74$ non-self-RC ordered pairs, and retaining only the $40$ WC mirror buckets plus the $76$ ordered self-RC pairs $(x, \mathrm{rc}(x))$:
$$
\begin{aligned}
\mathrm{LHS} &\;\ge\; 2{,}888 \sum_{b \in \mathcal{B}_{\mathrm{WC}}} (12 - 3c_b) \;+\; 1{,}444 \sum_{x \in U} (5 - 2s(x))(2s(x)) \\
&\;=\; 2{,}888 \left(480 + \sum_{x \in U} \bigl(s(x)(5 - 2s(x)) - 3s(x)\bigr)\right) \\
&\;=\; 2{,}888 \left(480 - 2\sum_{x \in U} s(x)(s(x) - 1)\right) \\
&\;\ge\; 2{,}888 \bigl(480 - 2 \cdot 76 \cdot 2\bigr) \;=\; 2{,}888 \cdot 176 \;=\; 508{,}288 \;>\; 0 \;=\; \mathrm{RHS}(76),
\end{aligned}
$$
since $s(x)(s(x) - 1) \le 2$ for every $s(x) \in \{0, 1, 2\}$!

*(Even faster zero-sum rigidity corollary: since $\mathrm{RHS}(76) = 0$ and every term on the LHS is $\ge 0$, every ordered pair $(x, y)$ must satisfy $d_H(x, y) \in \{15, 20\}$; because $d_H(x, \mathrm{rc}(x))$ is even, $d_H(x, \mathrm{rc}(x)) = 20$ for all $x \in U$, forcing $s(x) = 0$ for all $x$ and hence $c_b = 0$ on all $40$ WC mirror buckets, giving $\mathrm{LHS} \ge 2{,}888 \cdot 40 \cdot (-4)(-5) = 2{,}310{,}400 > 0$!)*

Thus no $38$-pair RC code exists. Deleting $M - 38$ RC pairs from any $M \ge 38$ RC code yields a $38$-pair RC code; by hereditary monotonicity, **$A_4^{\mathrm{GC,RC}}(20, 15, 10) \le 37$**. $\blacksquare$

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $20$ sorted canonical 20-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus the 2-seed $\mathbb{Z}_5 \times \mathbb{Z}_2(\mathrm{sw}_3)$ algebraic construction, distance histograms, SHA-256 digests, and the complete 7-feature Gram sum-of-squares Master Identity + RC Mirror-Pair Obstruction certificate. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["20", "37"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["20", "37"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 20 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 40
assert all(len(w) == 20 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 10 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) == 16 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(40) for j in range(i + 1, 40)) == 15
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "7e59ec063494147c598eb4ddb6b83f1f35571bc3ec9c04a7cc6b45ffce8d4af0"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "42c7c7c8d4d55a3df5305651435f8e9e39485e562fb3df32e072faf2c0c033f0"

ub = rep["upper_bound_certificate"]
assert ub["orbit_states_verified"] == 506 and ub["certified_gc_upper"] == 76
assert ub["master_rhs_m77"] == -394440 and ub["master_rhs_m76"] == 0
assert ub["rc_m76_unconditional_lhs_lb"] == 508288 and ub["rc_m76_rigidity_lhs_lb"] == 2310400
assert ub["refuted_rc_pairs"] == 38 and ub["certified_rc_upper"] == 37
print("Verified 20 <= A_4^{GC,RC}(20, 15, 10) <= 37")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `0.5795 s` (Run 1) and `0.2767 s` (Run 2); in-container Python 3.12.16 runtime `0.1240 s` (`0.1342 s` user, `0.0192 s` sys; `<= 10 s`).
- **Peak RSS**: `16,896 KiB` (`16.50 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `2,296` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs (SHA-256 `3d8bfe739d473ee0a58bf18b3ed67b456a1193b369ef029054c87c57a30ecfcd`), final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness audit (`20` reps, `40` closure words, `780` pairs, `min_d = 15`, `self_d = 16` and state `(6, 2, 2)` on all `40` words, 2-seed $\mathbb{Z}_5 \times \mathbb{Z}_2(\mathrm{sw}_3)$ reconstruction, $\mathbb{Z}_5 \times \mathbb{Z}_2^2$ invariance, uniform `10`/pos base balance, `G_mir = 80, W_GC = W_AT = 40`, and direct C++20 Master Identity equality `LHS = RHS = 27,360,000`), external `shasum -a 256` digest match, static Python AST audit (`0` floats/complex, `0` `ast.Div`, only `{hashlib, json, math}`), independent zero-formula-reuse UB audit (explicit random-subset Gram-matrix PSD check across `25` random ordinary and RC-closed subsets of $S(20, 10)$ with `min_eig = +9.869e+04` and exact integer Master Identity equality `25/25`, exact `fractions.Fraction` Hahn/Krawtchouk $S(20, 10)$ zonal-spherical match across all `506` states with coefficients `[9120, 9120, 7220, 17100, 34200, 34200, 72200]` summing to `183,160`, raw $S(20, 10)$ Delsarte LP confirmation `78.6206896552`, and independent exact polynomial & RC Mirror-Pair Obstruction verification), programmatic README numeric cross-check, and verbatim README snippet execution under `-I -B -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it builds on the prior `dna-codes-constant-gc-content` submissions `#1032 (mrcoven94-161, A_4^{GC,RC}(14, 9, 7) = [56, 274])`, `#1015 (mrcoven94-160, A_4^{GC,RC}(16, 12, 8) = [28, 29])`, `#997 (mrcoven94-159, A_4^{GC,RC}(17, 11, 8) = [91, 450])`, `#984 (mrcoven94-158, A_4^{GC,RC}(13, 8, 6) = [79, 383])`, `#979 (mrcoven94-157, A_4^{GC,RC}(12, 9, 6) = [14, 21])`, sibling ordinary constant-GC submission `#774 (mrcoven94-85, A_4^{GC}(20, 15, 10) = [53, 76])`, `#956 (mrcoven94-156)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
