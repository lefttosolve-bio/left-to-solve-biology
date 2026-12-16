# 56 reverse-complement constant-GC DNA pairs and strict RC separation at $(14, 9, 7)$

$$
\boxed{56 \le A_4^{\mathrm{GC,RC}}(14, 9, 7) \le 274}
$$

This submission establishes a new lower bound and a strictly tightened upper bound on a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(14, 9, 7)$ of length $n = 14$, minimum Hamming distance $d = 9$, and constant GC content $w = 7$ ($n / 2$). Under the standard reverse-complement (RC) closure convention, a code of size $M$ consists of $M$ canonical representatives $C$ whose full closure $U = C \cup \mathrm{rc}(C)$ contains $2M$ distinct DNA words satisfying $d_H(x, y) \ge 9$ for all distinct $x, y \in U$ (including $d_H(x, \mathrm{rc}(x)) \ge 9$ for every $x \in C$).

The explicit lower-bound witness is a **100% pure-algebraic 2-seed $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ code** containing **$56$ sorted canonical 14-letter DNA representatives** ($112$ distinct words in $U = C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $7$, zero self-RC fixed points, **constant self-RC association-scheme state $(r, j, t) = (3, 2, 2)$** ($d_H(x, \mathrm{rc}(x)) = 10$ for every word in $U$), exact minimum pairwise Hamming distance $9$ across all $\binom{112}{2} = 6{,}216$ unordered pairs, exact global base balance `{'A': 392, 'C': 392, 'G': 392, 'T': 392}`, uniform per-position base balance (`28` each of `A, C, G, T` at every coordinate $0 \le i \le 13$), **global optimality over all $5{,}354$ valid $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ orbits of $S(14, 7)$**, and **100% exhaustive ambient maximality** across all $56{,}229{,}888$ DNA words ($28{,}114{,}944$ RC pairs) of $S(14, 7)$ (**zero** RC survivors and **zero** ordinary constant-GC survivors). It beats every published benchmark with **zero open PRs on $A_4^{\mathrm{GC,RC}}(14, 9, 7)$**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(14, 9, 7)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2005/2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 49 | +7 | +14.2857% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 49 | +7 | +14.2857% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 49 | +7 | +14.2857% |
| [`owhs/DNA_GC_codes_2026` (`GCRC_n14_d9`, Oct 2026)](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) | 52 | +4 | +7.6923% |

The upper bound **$A_4^{\mathrm{GC,RC}}(14, 9, 7) \le 274$** achieves **strict pure-RC separation** below both:
- the raw $S(14, 7)$ Delsarte LP ceiling ($\lfloor 557.312977 / 2 \rfloor = 278$, **$-4$ RC pairs**), and
- the halved ordinary constant-GC ceiling from sibling PR `#796` ($A_4^{\mathrm{GC}}(14, 9, 7) \in [136, 550]$, halved ceiling $\lfloor 550 / 2 \rfloor = 275$, **$-1$ RC pair**—note that ordinary $S(14, 7)$ PSD + degree-$\le 3$ occupancy alone, and even adding odd-$r$ self-pair parity alone, still leaves $M = 275$ ($m = 550$) feasible!).

The upper bound is certified by a **100% pure-integer Farkas refutation of $M = 275$ ($m = 550$ words)** combining $16$ degree-$\le 3$ $S(14, 7)$ PSD modes, $4$ degree-$3$ occupancy cells, the **Odd-$W$ Self-Pair Parity Theorem** on $S(14, 7)$, and a **single symmetric Watson–Crick Mirror-Pair Collision Inequality** (unit weight $1$) at common denominator $L = 2{,}425{,}500$ (exact integer margin $+2{,}753{,}670{,}300 > 0$), followed by hereditary monotonicity.

---

## Scope, uniqueness, and cell selection

All `169` open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#1015` (including `#1015 (mrcoven94-160)` on $A_4^{\mathrm{GC,RC}}(16, 12, 8)$, `#997 (mrcoven94-159)` on $A_4^{\mathrm{GC,RC}}(17, 11, 8)$, and sibling ordinary constant-GC PR `#796` on $A_4^{\mathrm{GC}}(14, 9, 7) \in [136, 550]$) were audited live: **zero open PRs** touch $A_4^{\mathrm{GC,RC}}(14, 9, 7)$. In `owhs/DNA_GC_codes_2026`, `GCRC_n14_d9` reaches `52` via a `M13.6+1|swap|rc` (`|G| = 24`) orbit union + max-weight clique tabu + word-level polish; our 2-seed $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ algebraic construction surpasses it by $+4$ RC pairs (`+8` DNA words) with zero post-hoc search polish, while our WC mirror-pair collision theorem breaks the ordinary constant-GC halved ceiling $275$ down to $274$.

---

## Lower-bound construction: 2-seed $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ algebraic code

### 1. Explicit 2-seed generator and symmetry group
Partition the $14$ coordinate positions into the $7$ mirror pairs $\{i, 13 - i\}$ ($0 \le i \le 6$). Define three involutory/cyclic automorphisms of $S(14, 7)$ that all **commute with reverse-complement** $\mathrm{rc}(x)_k = \overline{x_{13 - k}}$:
- **Mirror-pair cyclic shift $\sigma$** (order $7$): $(\sigma x)_{(i + 1) \bmod 7} = x_i$ and $(\sigma x)_{13 - ((i + 1) \bmod 7)} = x_{13 - i}$ for $0 \le i \le 6$. Because $\sigma$ permutes the $7$ mirror pairs as a single $7$-cycle while preserving left/right orientation inside each pair, $\sigma \circ \mathrm{rc} = \mathrm{rc} \circ \sigma$.
- **Watson–Crick base complement $\tau_1 = \mathrm{sw}_3$** (order $2$): $\mathrm{A} \leftrightarrow \mathrm{T}$, $\mathrm{C} \leftrightarrow \mathrm{G}$ at every coordinate.
- **Balanced GC–AT involution $\tau_2 = \mathrm{sw}_{\mathrm{GC}}$** (order $2$): $\mathrm{A} \leftrightarrow \mathrm{C}$, $\mathrm{T} \leftrightarrow \mathrm{G}$ at every coordinate. Because $w = 7 = n - 7$, $\tau_2$ preserves GC weight $7$, and $\overline{\tau_2(b)} = \tau_2(\overline{b})$ for every $b \in \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, so $\tau_2 \circ \mathrm{rc} = \mathrm{rc} \circ \tau_2$.

Together $G = \langle \sigma, \tau_1, \tau_2 \rangle \cong \mathbb{Z}_7 \times \mathbb{Z}_2^2$ (order $28$) acts on RC pairs $\{w, \mathrm{rc}(w)\}$, and $\widetilde{G} = \langle \sigma, \tau_1, \tau_2, \mathrm{rc} \rangle \cong \mathbb{Z}_7 \times \mathbb{Z}_2^3$ (order $56$) acts on $S(14, 7)$. Taking the disjoint union of the two size-28 $G$-orbits of the canonical seeds:
- $s_1 = \text{\texttt{AAATCACCCGCGAT}}$ ($28$ RC pairs $= 56$ DNA words),
- $s_2 = \text{\texttt{AAGCTGCCCTATTG}}$ ($28$ RC pairs $= 56$ DNA words),

yields **$56$ canonical ASCII representatives** ($w < \mathrm{rc}(w)$) and **$112$ distinct DNA words** in $U = C \cup \mathrm{rc}(C)$ with $\widetilde{G}$-invariance, exact constant self-RC state $(r, j, t) = (3, 2, 2)$ ($d_H(x, \mathrm{rc}(x)) = 10$, $n_{\mathrm{GG}} = n_{\mathrm{AA}} = 2$, $w_{\mathrm{GC}} = w_{\mathrm{AT}} = 1$ for every $x \in U$), and exact uniform per-position base balance (`28` of each letter at all $14$ positions).

### 2. Exhaustive $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ optimality & 56,229,888-word ambient maximality
- An exhaustive C++20 scan over all $5{,}354$ valid $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ orbits of $S(14, 7)$ (`0.22 s`) confirmed that $M = 56$ ($2 \times 28$) is the **exact global maximum** among all $\mathbb{Z}_7 \times \mathbb{Z}_2^2$-invariant RC codes at $(14, 9, 7)$.
- An independent C++20 bitset scan (`0.336 s`, exit `0`) over all $\binom{14}{7} \cdot 2^{14} = 56{,}229{,}888$ DNA words ($28{,}114{,}944$ RC pairs) of $S(14, 7)$ verified that **zero words** anywhere in $S(14, 7)$ lie at Hamming distance $\ge 9$ from all $112$ words of $U$ (`gc_survivors = 0`, `rc_survivors = 0`)—proving $U$ is **100% ambient-maximal** both as an RC code and even as an ordinary constant-GC code.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{112}{2} = 6{,}216$ unordered pairs in $U = C \cup \mathrm{rc}(C)$, all $56$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{56}{2} = 1{,}540$ unordered rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (satisfying $2\,h_{\mathrm{rr}}(d) + 2\,h_{\mathrm{rrc}}(d) + h_{\mathrm{self}}(d) = h_{\mathrm{all}}(d)$ for every $d$):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{56}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs $\binom{56}{2}$ | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–8 | 0 | 0 | 0 | 0 |
| 9 | 0 | 554 | 482 | 2,072 |
| 10 | 56 | 246 | 174 | 896 |
| 11 | 0 | 396 | 444 | 1,680 |
| 12 | 0 | 192 | 228 | 840 |
| 13 | 0 | 114 | 138 | 504 |
| 14 | 0 | 38 | 74 | 224 |
| **Total** | **56** | **1,540** | **1,540** | **6,216** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $56$ sorted canonical representatives: `6c59f8088e813cb2d13319468f0d447deed44edebfa8f1938d652d7b42bca27a`
- $112$ sorted words of $C \cup \mathrm{rc}(C)$: `2d2e7923e90445718d84023c6874dbc84421f22c741e6c0a5cb52df44b67bb13`

---

## Upper-bound proof: Odd-$r$ Self-Pair Parity + Symmetric WC-Mirror Collision Cut ($A_4^{\mathrm{GC,RC}}(14, 9, 7) \le 274$)

Let $U = C \cup \mathrm{rc}(C) \subset S(14, 7)$ be any closed RC code of size $m = 2M$ with $d_H(x, y) \ge 9$ for all distinct $x, y \in U$. Pairs $(x, y) \in S(14, 7)^2$ partition into $204$ association-scheme states $s = (r, j, t)$ ($0 \le r \le 7$, $0 \le j, t \le 7 - r$), where $r = |\{i : x_i \in \{\mathrm{C}, \mathrm{G}\}, y_i \in \{\mathrm{A}, \mathrm{T}\}\}|$, $j = |\{i : x_i, y_i \in \{\mathrm{C}, \mathrm{G}\}, x_i \ne y_i\}|$, $t = |\{i : x_i, y_i \in \{\mathrm{A}, \mathrm{T}\}, x_i \ne y_i\}|$, and $d_H(x, y) = 2r + j + t$. Filtering to $d_H \ge 9$ leaves **$111$ admissible nonzero states** $\mathcal{S}_{\mathrm{adm}}$. Decompose the normalized pair distribution of $U$ into non-self pairs $B_s \ge 0$ ($\sum_{s \in \mathcal{S}_{\mathrm{adm}}} B_s = m - 2$) and self-RC pairs $p_s \ge 0$ ($\sum_{s \in \mathcal{S}_{\mathrm{self}}} p_s = 1$), so total nonzero pair frequency in state $s$ is $A_s = B_s + p_s$ (with $A_{(0,0,0)} = 1$).

### 1. Odd-$W$ Self-Pair Parity Theorem on $S(14, 7)$
For any word $x \in S(14, 7)$, let $n_{\mathrm{GG}}(x)$, $n_{\mathrm{AA}}(x)$, and $n_{\mathrm{GA}}(x)$ count the mirror pairs $\{p, 13 - p\}$ ($0 \le p \le 6$) holding two GC bases, two AT bases, or one of each; let $w_{\mathrm{GC}}(x)$ and $w_{\mathrm{AT}}(x)$ count those that are Watson–Crick ($\{(\mathrm{C}, \mathrm{G}), (\mathrm{G}, \mathrm{C})\}$ and $\{(\mathrm{A}, \mathrm{T}), (\mathrm{T}, \mathrm{A})\}$). Counting GC bases across the $7$ mirror pairs yields $2\,n_{\mathrm{GG}}(x) + n_{\mathrm{GA}}(x) = 7$ and $n_{\mathrm{AA}}(x) = n_{\mathrm{GG}}(x)$. Since $\mathrm{rc}$ swaps $p \leftrightarrow 13 - p$ while preserving $\{\mathrm{C}, \mathrm{G}\}$ and $\{\mathrm{A}, \mathrm{T}\}$:
- $r(x, \mathrm{rc}(x)) = n_{\mathrm{GA}}(x) = 7 - 2\,n_{\mathrm{GG}}(x) \in \{1, 3, 5, 7\}$ is **always odd**,
- $j(x, \mathrm{rc}(x)) = 2\,(n_{\mathrm{GG}}(x) - w_{\mathrm{GC}}(x))$ and $t(x, \mathrm{rc}(x)) = 2\,(n_{\mathrm{AA}}(x) - w_{\mathrm{AT}}(x))$ are **always even**,
- $d_H(x, \mathrm{rc}(x)) = 2r + j + t = 14 - 2\,(w_{\mathrm{GC}}(x) + w_{\mathrm{AT}}(x))$ is **even**, so $d_H \ge 9 \implies d_H(x, \mathrm{rc}(x)) \ge 10$ and $w_{\mathrm{GC}}(x) + w_{\mathrm{AT}}(x) = (14 - 2r - j - t) / 2 \in \{0, 1, 2\}$.

This restricts the support of $p$ to exactly **$17$ odd-$r$ admissible self-RC states** $\mathcal{S}_{\mathrm{self}} \subset \mathcal{S}_{\mathrm{adm}}$.

### 2. Three exact families of linear inequalities on $(B, p)$
1. **Association-scheme PSD inequalities** (16 degree-$\le 3$ modes $(a, b, \ell)$ with $1 \le a + b + \ell \le 3$): for each orthogonal zonal spherical function $Q_{a,b,\ell}(r, j, t) = K_a(7-r; j)\,K_b(7-r; t)\,E_{a,b,\ell}(r)$ with $Q_{a,b,\ell}(0,0,0) > 0$, positive semidefiniteness gives
   $$
   -\sum_{s \in \mathcal{S}_{\mathrm{adm}}} \frac{Q_{a,b,\ell}(s)}{Q_{a,b,\ell}(0,0,0)}\,(B_s + p_s) \;\le\; 1.
   $$
2. **Degree-3 occupancy inequalities** (4 pure matched-base cells $(a, b, 0, 0) \in \{(0,3,0,0), (3,0,0,0), (1,2,0,0), (2,1,0,0)\}$): counting collisions across all $n_c = \binom{14}{a}\binom{14-a}{b} 2^{a+b}$ labeled 3-coordinate buckets with total hits $m C_0 = m\binom{7}{a}\binom{7}{b}$ gives by discrete convexity of $c \mapsto c^2$ (with $m C_0 = q\,n_c + e$, $0 \le e < n_c$, $\mathrm{coll}(m) = (n_c - e)q^2 + e(q+1)^2$)
   $$
   -\sum_{s \in \mathcal{S}_{\mathrm{adm}}} \frac{\binom{7-r-j}{a}\binom{7-r-t}{b}}{C_0}\,(B_s + p_s) \;\le\; 1 - \frac{\mathrm{coll}(m)}{m\,C_0}.
   $$
3. **Single Symmetric Watson–Crick Mirror-Pair Collision Inequality**: consider all $728 = 2\binom{14}{2} \cdot 4$ two-coordinate homogeneous-pair buckets $(u < v, \alpha, \beta)$ with either $\alpha, \beta \in \{\mathrm{C}, \mathrm{G}\}$ or $\alpha, \beta \in \{\mathrm{A}, \mathrm{T}\}$, whose occupancies $c_b$ sum to $2\binom{7}{2}m = 42m$ and satisfy $\sum_{b=1}^{728} c_b(c_b - 1) = \sum_{x \ne y \in U} \bigl[\binom{a_{\mathrm{GC}}(x,y)}{2} + \binom{a_{\mathrm{AT}}(x,y)}{2}\bigr] = m\sum_{s \in \mathcal{S}_{\mathrm{adm}}} K_{\mathrm{sym}}(s)(B_s + p_s)$ where $K_{\mathrm{sym}}(r,j,t) = \binom{7-r-j}{2} + \binom{7-r-t}{2}$. Partition these $728$ buckets into:
   - the **$28$ Watson–Crick mirror buckets** ($7$ mirror pairs $\{p, 13-p\}$ $\times$ $4$ WC patterns $\{(\mathrm{C},\mathrm{G}), (\mathrm{G},\mathrm{C}), (\mathrm{A},\mathrm{T}), (\mathrm{T},\mathrm{A})\}$): each bucket is fixed setwise by the free involution $\mathrm{rc}$ on $U$, so its occupancy $c_b = 2k_b$ is **even**, giving $c_b(c_b - 1) - (49 c_b - 624) = 4(k_b - 12)(k_b - 13) \ge 0$ for all $k_b \in \mathbb{Z}$; their total occupancy is $W_{\mathrm{tot}} = \sum_{x \in U}(w_{\mathrm{GC}}(x) + w_{\mathrm{AT}}(x)) = m\sum_{s \in \mathcal{S}_{\mathrm{self}}} p_s \frac{14 - 2r_s - j_s - t_s}{2}$;
   - the **$700$ remaining buckets** (total occupancy $42m - W_{\mathrm{tot}}$): for every integer $c_b \in \mathbb{Z}$, $c_b(c_b - 1) - (62 c_b - 992) = (c_b - 31)(c_b - 32) \ge 0$.

   Summing over all $728$ buckets yields the single exact inequality
   $$
   -\sum_{s \in \mathcal{S}_{\mathrm{adm}}} m\,K_{\mathrm{sym}}(s)\,B_s \;-\; \sum_{s \in \mathcal{S}_{\mathrm{self}}} m\Bigl[K_{\mathrm{sym}}(s) + 13\,\frac{14 - 2r_s - j_s - t_s}{2}\Bigr]\,p_s \;\le\; 711{,}872 - 2{,}604\,m.
   $$
   At $m = 550$ ($M = 275$), the right-hand side is $711{,}872 - 1{,}432{,}200 = -720{,}328$.

### 3. Exact pure-integer Farkas contradiction at $M = 275$ ($m = 550$)
Combining the $16$ PSD modes, $4$ occupancy cells, and the single WC-mirror inequality with primitive ($\gcd = 1$) $\mathrm{GC} \leftrightarrow \mathrm{AT}$-symmetric positive integer weights:
- **16 PSD weights**: `(0,0,2): 22549`, `(0,0,3): 28450`, `(0,1,0)=(1,0,0): 3797`, `(0,1,1)=(1,0,1): 51226`, `(0,1,2)=(1,0,2): 85351`, `(0,2,0)=(2,0,0): 7573`, `(0,2,1)=(2,0,1): 52159`, `(1,1,0): 104384`, `(1,1,1): 250363`, `(1,2,0)=(2,1,0): 125182`;
- **4 occupancy weights**: `(0,3,0,0)=(3,0,0,0): 250250`, `(1,2,0,0)=(2,1,0,0): 49597`;
- **1 WC-mirror weight**: `1`,

and scaling every term by the exact integer common denominator $L = \mathrm{lcm}(\{Q_{a,b,\ell}(0,0,0)\}, \{550\,C_0\}) = 2{,}425{,}500$, every hypothetical $275$-pair ($550$-word) RC code must satisfy
$$
\sum_{s \in \mathcal{S}_{\mathrm{adm}}} c_B(s)\,B_s + \sum_{s \in \mathcal{S}_{\mathrm{self}}} c_p(s)\,p_s \;\le\; \mathrm{RHS}_L = -8{,}030{,}744{,}530{,}200.
$$
Yet direct exact integer evaluation across all $111$ admissible states and $17$ odd-$r$ self-RC states verifies
- $\min_{s \in \mathcal{S}_{\mathrm{adm}}} c_B(s) = -14{,}591{,}346{,}000$ (attained at $(2, 0, 5)$ and $(2, 5, 0)$),
- $\min_{s \in \mathcal{S}_{\mathrm{self}}} c_p(s) = -31{,}933{,}251{,}900$ (attained at $(1, 2, 6)$ and $(1, 6, 2)$),

so since $B_s \ge 0$ ($\sum B_s = 548$) and $p_s \ge 0$ ($\sum p_s = 1$),
$$
\mathrm{LHS}_L \;\ge\; 548 \cdot (-14{,}591{,}346{,}000) + (-31{,}933{,}251{,}900) \;=\; -8{,}027{,}990{,}859{,}900 \;>\; -8{,}030{,}744{,}530{,}200 \;=\; \mathrm{RHS}_L,
$$
an exact strict integer contradiction with margin **$+2{,}753{,}670{,}300 > 0$** (unscaled $+9{,}178{,}901 / 8{,}085 \approx +1{,}135.30$). Thus no $275$-pair RC code exists. Deleting $M - 275$ RC pairs from any $M \ge 275$ RC code yields a $275$-pair RC code; by hereditary monotonicity, **$A_4^{\mathrm{GC,RC}}(14, 9, 7) \le 274$**. $\blacksquare$

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $56$ sorted canonical 14-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus the 2-seed $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ algebraic construction, distance histograms, SHA-256 digests, and the complete pure-integer Farkas upper-bound certificate. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["56", "274"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["56", "274"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 56 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 112
assert all(len(w) == 14 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 7 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) == 10 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(112) for j in range(i + 1, 112)) == 9
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "6c59f8088e813cb2d13319468f0d447deed44edebfa8f1938d652d7b42bca27a"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "2d2e7923e90445718d84023c6874dbc84421f22c741e6c0a5cb52df44b67bb13"

ub = rep["upper_bound_certificate"]
assert ub["refuted_rc_pairs"] == 275 and ub["certified_rc_upper"] == 274
assert ub["common_denominator_L"] == 2425500 and ub["strict_margin_L"] == 2753670300
assert ub["lhs_lower_bound_L"] > ub["rhs_upper_bound_L"]
print("Verified 56 <= A_4^{GC,RC}(14, 9, 7) <= 274")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `1.069 s` (Run 1) and `0.528 s` (Run 2); in-container Python 3.12.16 runtime `0.0742 s` (`0.0961 s` user, `0.0198 s` sys; `<= 10 s`).
- **Peak RSS**: `17,152 KiB` (`16.75 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `3,211` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs (SHA-256 `24aa39af0733863f19be5877131ec6829b9ab81af6e20d66b2b2d9c90f9c5a32`), final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness audit (`56` reps, `112` closure words, `6,216` pairs, `min_d = 9`, `self_d = 10` on all `56` reps, 2-seed $\mathbb{Z}_7 \times \mathbb{Z}_2^2$ reconstruction, uniform `28`/pos base balance, `G_mir = 224, W_GC = W_AT = 112`), exhaustive C++20 ambient maximality audit across all `56,229,888` words (`28,114,944` RC pairs) of $S(14, 7)$ (`0` GC survivors, `0` RC survivors, `0.336 s`, exit `0`), external `shasum -a 256` digest match, static Python AST audit (`0` floats/complex, `0` `ast.Div`, only `{functools, hashlib, json, math}`), independent zero-formula-reuse UB audit (explicit full $1{,}280 \times 1{,}280$ $S(6, 3)$ single-eigenvalue PSD eigenspace check for all `16` active modes with `min_eig = -1.33e-11`, exact $S(14, 7)$ Bose–Mesner orthogonality and valency sum `56,229,888`, Monte-Carlo RC-code audit across $M \in [2, 200]$, and independent `fractions.Fraction` Farkas re-verification yielding exact `+9,178,901 / 8,085`), programmatic README numeric cross-check, and verbatim README snippet execution under `-I -B -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it builds on the prior `dna-codes-constant-gc-content` submissions `#1015 (mrcoven94-160, A_4^{GC,RC}(16, 12, 8) = [28, 29])`, `#997 (mrcoven94-159, A_4^{GC,RC}(17, 11, 8) = [91, 450])`, `#984 (mrcoven94-158, A_4^{GC,RC}(13, 8, 6) = [79, 383])`, `#979 (mrcoven94-157, A_4^{GC,RC}(12, 9, 6) = [14, 21])`, sibling ordinary constant-GC submission `#796 (A_4^{GC}(14, 9, 7) = [136, 550])`, `#956 (mrcoven94-156)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
