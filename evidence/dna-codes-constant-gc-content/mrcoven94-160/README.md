# 28 reverse-complement constant-GC DNA pairs and strict RC separation at $(16, 12, 8)$

$$
\boxed{28 \le A_4^{\mathrm{GC,RC}}(16, 12, 8) \le 29}
$$

This submission improves a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(16, 12, 8)$ of length $n = 16$, minimum Hamming distance $d = 12$, and constant GC content $w = 8$ ($n / 2$)—closing **85.7% of the classic literature gap** ($[24, 31] \to [28, 29]$, gap $1$, $96.55\%$ of proven optimality) and **75.0% of the 2026 gap** ($[26, 30] \to [28, 29]$). Under the standard reverse-complement (RC) closure convention, a code of size $M$ consists of $M$ canonical representatives $C$ whose full closure $U = C \cup \mathrm{rc}(C)$ contains $2M$ distinct DNA words satisfying $d_H(x, y) \ge 12$ for all distinct $x, y \in U$ (including $d_H(x, \mathrm{rc}(x)) \ge 12$ for every $x \in C$).

The explicit lower-bound witness is a **100% pure algebraic $\mathbb{F}_2^6$ reversal-equivariant affine subcode** containing **$28$ sorted canonical 16-letter DNA representatives** ($56$ distinct words in $U = C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $8$, zero self-RC fixed points, **only two pairwise distances $d_H \in \{12, 16\}$** across all $\binom{56}{2} = 1{,}540$ unordered pairs (`12: 1456`, `16: 84`), self-RC distances in $\{12, 16\}$ (`12: 16`, `16: 12`), exact global base balance `{'A': 224, 'C': 224, 'G': 224, 'T': 224}`, uniform per-position GC counts `[28, ..., 28]` at all $16$ positions, $\mathrm{sw}_3$-invariance ($\mathrm{A} \leftrightarrow \mathrm{T}, \mathrm{C} \leftrightarrow \mathrm{G}$ partitioning $U$ into $12$ size-4 orbits and $4$ palindromic size-2 orbits), and **100% exhaustive ambient maximality** as an RC code across all $421{,}724{,}160$ RC pairs ($843{,}448{,}320$ DNA words) of $S(16, 8)$. It beats every published benchmark with **zero open PRs on either $A_4^{\mathrm{GC,RC}}(16, 12, 8)$ or $A_4^{\mathrm{GC}}(16, 12, 8)$**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(16, 12, 8)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2005/2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 24 | +4 | +16.6667% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 24 | +4 | +16.6667% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 24 | +4 | +16.6667% |
| [`owhs/DNA_GC_codes_2026` (`GCRC_n16_d12`, Oct 2026)](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) | 26 | +2 | +7.6923% |

The upper bound **$A_4^{\mathrm{GC,RC}}(16, 12, 8) \le 29$** establishes a **strict pure-RC separation theorem**
$$
2\,A_4^{\mathrm{GC,RC}}(16, 12, 8) \;\le\; 58 \;<\; 60 \;=\; A_4^{\mathrm{GC}}(16, 12, 8),
$$
beating BOTH the raw $S(16, 8)$ Delsarte LP ceiling ($\lfloor 62.6087 / 2 \rfloor = 31$, **$-2$ RC pairs**) and the exact GC-only halving ceiling ($\lfloor A_4^{\mathrm{GC}}(16, 12, 8) / 2 \rfloor = \lfloor 60 / 2 \rfloor = 30$, **$-1$ RC pair**—impossible to improve by any ordinary constant-GC bound because $A_4^{\mathrm{GC}}(16, 12, 8) = 60$ is exact!). The proof uses a **single elementary pure-integer 6-feature Gram sum-of-squares identity** (zero floats, zero divisions, zero LP solver) together with an **RC Mirror-Pair Rigidity Obstruction** on the $32$ Watson–Crick mirror-pair buckets. Whether $A_4^{\mathrm{GC,RC}}(16, 12, 8)$ equals $28$ or $29$ remains open.

---

## Scope, uniqueness, and cell selection

All `168` open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#997` (including `#997 (mrcoven94-159)` on $A_4^{\mathrm{GC,RC}}(17, 11, 8)$, `#984 (mrcoven94-158)` on $A_4^{\mathrm{GC,RC}}(13, 8, 6)$, and `#979 (mrcoven94-157)` on $A_4^{\mathrm{GC,RC}}(12, 9, 6)$) were audited live: **zero open PRs** touch either $A_4^{\mathrm{GC,RC}}(16, 12, 8)$ or ordinary $A_4^{\mathrm{GC}}(16, 12, 8)$. In `owhs/DNA_GC_codes_2026`, `GCRC_n16_d12` reaches `26` via a `D4/4|swap|rc` (`|G| = 32`) orbit union + max-weight clique tabu + word-level polish; our algebraic code surpasses it by $+2$ RC pairs (`+4` words) while our mirror-pair rigidity theorem lowers the upper bound strictly below $30$ to $29$.

---

## Lower-bound construction: 4-string algebraic $\mathbb{F}_2^6$ reversal-equivariant $\mathrm{AG}(2, 4)$ subcode

### 1. Explicit 4-string $\mathbb{F}_2^6$ algebraic generator
Encode DNA letters as 2-bit integers via $\mathrm{A} \mapsto 0$, $\mathrm{T} \mapsto 1$, $\mathrm{C} \mapsto 2$, $\mathrm{G} \mapsto 3$, so bitwise XOR acts on $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}^{16} \cong \mathbb{F}_2^{32}$ and reverse-complement acts as $\mathrm{rc}(x)_i = x_{15-i} \oplus 1$. Fix the self-RC shift word $w_0 = \text{\texttt{AAAAAAAATTTTTTTT}}$ ($\mathrm{rc}(w_0) = w_0$) and three length-16 generator words together with their string reversals:
- $e_0 = \text{\texttt{GGACCGATTCCTCTAA}}$, $\mathrm{rev}(e_0) = \text{\texttt{AATCTCCTTAGCCAGG}}$,
- $e_1 = \text{\texttt{GCTCTAGGATGGTCAA}}$, $\mathrm{rev}(e_1) = \text{\texttt{AACTGGTAGGATCTCG}}$,
- $e_2 = \text{\texttt{CAACTTTCGCTGGACA}}$, $\mathrm{rev}(e_2) = \text{\texttt{ACAGGTCGCTTTCAAC}}$.

Let $V = \mathrm{span}_{\mathbb{F}_2}\{e_0, \mathrm{rev}(e_0), e_1, \mathrm{rev}(e_1), e_2, \mathrm{rev}(e_2)\}$ ($\dim_{\mathbb{F}_2} V = 6$, $|V| = 64$) and define the $64$-word affine code $C_{64} = w_0 \oplus V$. Because $\mathrm{rc}(w_0) = w_0$, reverse-complement acts on $C_{64}$ linearly as string reversal on $V$:
$$
\mathrm{rc}(w_0 \oplus v) = w_0 \oplus \mathrm{rev}(v) \in C_{64} \qquad (\forall\, v \in V).
$$
Direct verification inside `run.py` certifies that $C_{64}$ is a 2-distance $[16, 3, 12]_4$-type affine plane code (`1,920` pairs at $d = 12$, `96` pairs at $d = 16$) with exact GC-weight distribution `{0: 2, 8: 60, 16: 2}`:
1. Its $8$-word reversal-fixed subspace $w_0 \oplus \mathrm{fix}(\mathrm{rev})$ contains **all $4$ non-weight-8 words** ($\text{\texttt{AAAAAAAATTTTTTTT}}$, $\text{\texttt{TTTTTTTTAAAAAAAA}}$, $\text{\texttt{CGCCGCGCGCGCGGCG}}$, $\text{\texttt{GCGGCGCGCGCGCCGC}}$) plus **$4$ self-RC weight-8 palindromes** ($\text{\texttt{ATCGTCAGCTGACGAT}}$, $\text{\texttt{CCATCAGTACTGATGG}}$, $\text{\texttt{GGTAGTCATGACTACC}}$, $\text{\texttt{TAGCAGTCGACTGCTA}}$, each with $d_H(x, \mathrm{rc}(x)) = 0$).
2. Retaining all $60$ words of GC weight $8$ gives an exact optimal ordinary constant-GC code $U_{60} \subset S(16, 8)$ achieving $A_4^{\mathrm{GC}}(16, 12, 8) = 60$.
3. Removing the $4$ self-RC weight-8 palindromes leaves **all $64 - 8 = 56$ non-fixed words**—forming **$28$ canonical RC pairs** with $d_H(x, \mathrm{rc}(x)) \in \{12, 16\}$ and $d_H(x, y) \in \{12, 16\}$ across all $\binom{56}{2} = 1{,}540$ unordered pairs.

### 2. Exhaustive 843,448,320-word ambient maximality
An independent C++20 bitset scan (`1.81 s`, exit `0`) over all $\binom{16}{8} = 12{,}870$ weight-8 GC masks—covering all $843{,}448{,}320$ DNA words ($421{,}724{,}160$ RC pairs) of $S(16, 8)$—verified that:
- **Zero** words $x \in S(16, 8)$ with $d_H(x, \mathrm{rc}(x)) \ge 12$ have $d_H(x, u) \ge 12$ for all $u \in U$ (**100% RC-ambient-maximal**).
- Across the entire $843{,}448{,}320$-word ambient space $S(16, 8)$, the **only $4$ words** at distance $\ge 12$ from all $56$ words of $U$ are precisely the $4$ self-RC weight-8 palindromes ($d_H(x, \mathrm{rc}(x)) = 0$) completing $U$ to $U_{60}$.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{56}{2} = 1{,}540$ unordered pairs in $U = C \cup \mathrm{rc}(C)$, all $28$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{28}{2} = 378$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs:

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{28}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–11 | 0 | 0 | 0 | 0 |
| 12 | 16 | 364 | 356 | 1,456 |
| 13–15 | 0 | 0 | 0 | 0 |
| 16 | 12 | 14 | 22 | 84 |
| **Total** | **28** | **378** | **378** | **1,540** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $28$ sorted canonical representatives: `0df01f0d2573b7433a28f051c1e93a15a57f90b184cc9bbe139d90d149f7cad8`
- $56$ sorted words of $C \cup \mathrm{rc}(C)$: `6b464eebab0dc522f49cbce5577f17fe37d90ded766362810842c5d4676e5e52`

---

## Upper-bound proof: Elementary 6-feature Gram sum-of-squares + RC Mirror-Pair Rigidity ($A_4^{\mathrm{GC,RC}}(16, 12, 8) \le 29$)

For any word $x \in S(16, 8)$, set $\phi(c) = +1$ for $\mathrm{C}$, $-1$ for $\mathrm{G}$, $0$ for $\mathrm{A},\mathrm{T}$; $\psi(c) = +1$ for $\mathrm{A}$, $-1$ for $\mathrm{T}$, $0$ for $\mathrm{C},\mathrm{G}$; and $\gamma(c) = 1$ for $\mathrm{C},\mathrm{G}$, $0$ for $\mathrm{A},\mathrm{T}$. Define six elementary integer feature maps $\Phi_1, \dots, \Phi_6$:
- $\Phi_1(x) = (\phi(x_i))_{0 \le i < 16} \in \mathbb{Z}^{16}$ (weight $120$),
- $\Phi_2(x) = (\psi(x_i))_{0 \le i < 16} \in \mathbb{Z}^{16}$ (weight $120$),
- $\Phi_3(x) = (8\text{ if }\gamma(x_i)=\gamma(x_k)\text{ else }-7)_{0 \le i < k < 16} \in \mathbb{Z}^{120}$ (weight $1$),
- $\Phi_4(x) = (\phi(x_i)(8\text{ if }\gamma(x_k)=1\text{ else }-7))_{i \ne k} \in \mathbb{Z}^{240}$ (weight $2$),
- $\Phi_5(x) = (\psi(x_i)(8\text{ if }\gamma(x_k)=0\text{ else }-7))_{i \ne k} \in \mathbb{Z}^{240}$ (weight $2$),
- $\Phi_6(x) = (\phi(x_i)\psi(x_k))_{i \ne k} \in \mathbb{Z}^{240}$ (weight $450$).

Let $P(x, y) = \sum_{s=1}^6 w_s \langle \Phi_s(x), \Phi_s(y) \rangle$ with primitive weights $(120, 120, 1, 2, 2, 450)$ ($\gcd(120, 120, 1, 2, 2, 450, 40, 40, 10) = 1$). For every subset $U \subseteq S(16, 8)$,
$$
\sum_{x, y \in U} P(x, y) = \sum_{s=1}^6 w_s \Bigl\|\sum_{x \in U} \Phi_s(x)\Bigr\|_2^2 \;\ge\; 0
$$
is a **manifest sum of nonnegative integer squares**. Moreover, $P(x, y)$, $a_{\mathrm{GC}}(x, y) = |\{i : x_i = y_i \in \{\mathrm{C}, \mathrm{G}\}\}|$, $a_{\mathrm{AT}}(x, y) = |\{i : x_i = y_i \in \{\mathrm{A}, \mathrm{T}\}\}|$, and $d_H(x, y)$ are invariant under coordinate permutations $S_{16}$ and per-coordinate flips $\mathrm{C} \leftrightarrow \mathrm{G}$ and $\mathrm{A} \leftrightarrow \mathrm{T}$, whose orbits on $S(16, 8)^2$ are classified by the $285$ triples $(r, j, t)$ ($0 \le r \le 8$, $0 \le j, t \le 8 - r$, $102$ admissible with $d_H = 2r + j + t \ge 12$). Direct integer evaluation across all $285$ orbit representatives (and exact closed orbit formulas) verifies the **exact polynomial identity**
$$
P(x, y) + 60\Bigl(40\binom{a_{\mathrm{GC}}(x, y)}{2} + 40\binom{a_{\mathrm{AT}}(x, y)}{2} + 10\,a_{\mathrm{GC}}(x, y)\,a_{\mathrm{AT}}(x, y)\Bigr) \;=\; 6720 + 1200\,(d_H(x, y) - 12)(d_H(x, y) - 16)
$$
for all $x, y \in S(16, 8)$, with diagonal value $P(x, x) = 64{,}320$.

Now let $U \subseteq S(16, 8)$ be any code of size $m$ with $d_H(U) \ge 12$, and let $c_b$ count the words of $U$ hitting each 2-coordinate labeled bucket $b$ across the $480 = \binom{16}{2} \cdot 4$ GG buckets (total hits $28m$), $480$ AA buckets (total hits $28m$), and $960 = \binom{16}{2} \cdot 8$ GA buckets (total hits $64m$). Summing the identity over all $m^2$ ordered pairs $(x, y) \in U^2$ (keeping $P(x, x) = 64{,}320$ on the diagonal) and rewriting $c_b(c_b - 1) = (c_b - 3)(c_b - 4) + 6 c_b - 12$ on every bucket gives the **exact Master Identity**:
$$
\underbrace{\sum_{x, y \in U} P(x, y)}_{\ge 0} \;+\; 60\Biggl[40\!\sum_{b \in \mathrm{GG}} (c_b - 3)(c_b - 4) + 40\!\sum_{b \in \mathrm{AA}} (c_b - 3)(c_b - 4) + 10\!\sum_{b \in \mathrm{GA}} (c_b - 3)(c_b - 4)\Biggr] \;+\; 1200\!\sum_{x \ne y \in U} (d_H(x, y) - 12)(16 - d_H(x, y))
\;=\; 960\,(m - 60)(7m - 600).
$$
Every summand on the left-hand side is a nonnegative integer (since $(c_b - 3)(c_b - 4) \ge 0$ for all $c_b \in \mathbb{Z}$ and $12 \le d_H(x, y) \le 16$ for all $x \ne y \in U$). Three consequences follow immediately:
1. **Exact ordinary ceiling $A_4^{\mathrm{GC}}(16, 12, 8) = 60$**: setting $m = 61$ yields $\mathrm{RHS}(61) = 960 \cdot 1 \cdot (-173) = -166{,}080 < 0 \le \mathrm{LHS}$, contradicting the existence of any $61$-word code (and by hereditary monotonicity, any $m \ge 61$ code). Combined with $U_{60}$, $A_4^{\mathrm{GC}}(16, 12, 8) = 60$ is exact.
2. **Zero-sum rigidity at $m = 60$**: at $m = 60$, $\mathrm{RHS}(60) = 0$, forcing **every** $60$-word code $U \subset S(16, 8)$ at $d \ge 12$ to satisfy $d_H(x, y) \in \{12, 16\}$ and $c_b \in \{3, 4\}$ on all $1{,}920$ two-coordinate buckets. (Inside `run.py`, our concrete $U_{60}$ verifies every summand vanishes identically: all six $\|\sum \Phi_s\|_2^2 = 0$, all $1{,}920$ bucket excesses $= 0$, and all $32$ WC mirror-pair buckets have occupancy exactly $3$ because each contains $1$ self-RC palindrome $+ 1$ RC pair.)
3. **Strict RC Mirror-Pair Rigidity Obstruction ($A_4^{\mathrm{GC,RC}}(16, 12, 8) \le 29$)**: suppose $U = C \cup \mathrm{rc}(C)$ is a $30$-pair ($m = 60$) RC code with $d_H(U) \ge 12$. Consider the $32$ Watson–Crick mirror-pair buckets—$16$ GC-WC buckets $(p, 15 - p) \in \{(\mathrm{C}, \mathrm{G}), (\mathrm{G}, \mathrm{C})\}$ and $16$ AT-WC buckets $(p, 15 - p) \in \{(\mathrm{A}, \mathrm{T}), (\mathrm{T}, \mathrm{A})\}$ for $p \in \{0, \dots, 7\}$. Because $\mathrm{rc}$ maps each of these $32$ buckets **to itself** and acts **without fixed points** on $U$ ($d_H(x, \mathrm{rc}(x)) \ge 12 > 0$), every WC mirror-pair bucket occupancy $c_b = 2k$ is **even**. Since $(2k - 3)(2k - 4) - (4 - 2k) = 4(k - 1)(k - 2) \ge 0$ for all $k \in \mathbb{Z}$, summing over all $32$ WC buckets yields
$$
\sum_{b \in \mathrm{WC}} (c_b - 3)(c_b - 4) \;\ge\; \sum_{b \in \mathrm{WC}} (4 - c_b) \;=\; 32 \cdot 4 - \sum_{x \in U} t(x),
$$
where $t(x)$ is the number of Watson–Crick mirror pairs in $x$. Since $d_H(x, \mathrm{rc}(x)) = 16 - 2\,t(x) \ge 12$ forces $t(x) \le 2$ for every $x \in U$, we have $\sum_{x \in U} t(x) \le 60 \cdot 2 = 120$, so $\sum_{b \in \mathrm{WC}} (c_b - 3)(c_b - 4) \ge 128 - 120 = 8$. Weighting by $60 \cdot 40 = 2{,}400$ gives the strict integer contradiction
$$
\mathrm{LHS} \;\ge\; 60 \cdot 40 \cdot 8 \;=\; 19{,}200 \;>\; 0 \;=\; \mathrm{RHS}(60).
$$
Hence no $30$-pair RC code exists. Deleting $M - 30$ RC pairs from any $M \ge 30$ RC code would produce a $30$-pair RC code; by hereditary monotonicity, **$A_4^{\mathrm{GC,RC}}(16, 12, 8) \le 29$**. $\blacksquare$

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $28$ sorted canonical 16-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus the 4-string $\mathbb{F}_2^6$ algebraic generator, `U60` sharpness verification, distance histograms, SHA-256 digests, and the complete elementary 6-feature Gram + RC Mirror-Pair Rigidity upper-bound certificate. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["28", "29"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["28", "29"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 28 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 56
assert all(len(w) == 16 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 8 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) >= 12 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(56) for j in range(i + 1, 56)) == 12
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "0df01f0d2573b7433a28f051c1e93a15a57f90b184cc9bbe139d90d149f7cad8"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "6b464eebab0dc522f49cbce5577f17fe37d90ded766362810842c5d4676e5e52"

ub = rep["upper_bound_certificate"]
assert ub["orbit_states_verified"] == 285 and ub["master_rhs_m61"] == -166080
assert ub["master_rhs_m60"] == 0 and ub["rc_m60_lhs_lower_bound"] == 19200
assert ub["certified_gc_exact"] == 60 and ub["certified_rc_upper"] == 29
print("Verified 28 <= A_4^{GC,RC}(16, 12, 8) <= 29")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `1.547 s` (Run 1) and `0.636 s` (Run 2); in-container Python 3.12.16 runtime `0.1050 s` (`0.1238 s` user, `0.0252 s` sys; `<= 10 s`).
- **Peak RSS**: `17,016 KiB` (`16.62 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `2,662` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs (SHA-256 `892fa3f641005eee8d33ac213edacf5f31191437aa9dcb96ea224b7381c536ef`), final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness audit (`28` reps, `56` closure words, `1,540` pairs, `min_d = 12`, `64`-word affine reconstruction, `U60` exact zero-sum check), exhaustive C++20 ambient maximality audit across all `421,724,160` RC pairs (`843,448,320` words) of $S(16, 8)$ (`0` RC survivors, `4` self-RC palindromic GC survivors, `1.81 s`, exit `0`), external `shasum -a 256` digest match, static Python AST audit (`0` floats/complex, `0` `ast.Div`, only `{hashlib, json, math}`), independent zero-formula-reuse UB audit (explicit random-subset Gram-matrix PSD check + independent Hahn/Krawtchouk $S(16, 8)$ cross-check on all `285` states + exact symbolic multivariate polynomial verification), programmatic README numeric cross-check, and verbatim README snippet execution under `-I -B -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it builds on the prior `dna-codes-constant-gc-content` submissions `#997 (mrcoven94-159, A_4^{GC,RC}(17, 11, 8) = [91, 450])`, `#984 (mrcoven94-158, A_4^{GC,RC}(13, 8, 6) = [79, 383])`, `#979 (mrcoven94-157, A_4^{GC,RC}(12, 9, 6) = [14, 21])`, `#956 (mrcoven94-156)`, `#949 (mrcoven94-155)`, `#943 (mrcoven94-154)`, `#936 (mrcoven94-153)`, `#916 (mrcoven94-152)`, `#900 (mrcoven94-151)`, `#894 (mrcoven94-150)`, `#646 (mrcoven94-16)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
