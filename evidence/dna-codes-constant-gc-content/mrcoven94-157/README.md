# 14 reverse-complement constant-GC DNA pairs at $(12, 9, 6)$

$$
\boxed{14 \le A_4^{\mathrm{GC,RC}}(12, 9, 6) \le 21}
$$

This submission establishes a certified two-sided breakthrough on a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(12, 9, 6)$ of length $n = 12$, minimum Hamming distance $d = 9$, and constant GC content $w = 6$ ($n / 2$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 9$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 9$ for every $x \in C$).

The explicit lower-bound witness is a **mirror-preserving $\mathbb{Z}_6$ orbit code** generated from **only $4$ explicit seeds** (`6 + 6 + 1 + 1 = 14` canonical RC pairs, $28$ distinct 12-letter DNA words over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$), each with exact GC weight $6$, zero self-RC fixed points, minimum self-RC distance $10$ across all $14$ pairs (`10: 6`, `12: 8`), and minimum pairwise Hamming distance $9$ across all $\binom{28}{2} = 378$ unordered pairs in $C \cup \mathrm{rc}(C)$. It achieves a **$+16.67\%$ breakthrough** (`+2` reverse-complement pairs) over every published benchmark, with **zero open PRs on reverse-complement $A_4^{\mathrm{GC,RC}}(12, 9, 6)$** and **zero entries in `owhs/DNA_GC_codes_2026`**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(12, 9, 6)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`12 v`) | 12 | +2 | +16.6667% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 12 | +2 | +16.6667% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 12 | +2 | +16.6667% |

Simultaneously, the upper bound **$A_4^{\mathrm{GC,RC}}(12, 9, 6) \le 21$** is certified by a **completely elementary, pure-integer three-stage proof** combining the exact degree-1 $S(11, 5)$ association-scheme PSD dual ($A_4^{\mathrm{GC}}(11, 9, 5) \le 11$), one-step Johnson column-multiplicity rigidity at $m = 44$, and a **new RC Mirror-Pair Collision Obstruction** that refutes $M = 22$ ($m = 44$). This strictly separates reverse-complement codes from ordinary constant-GC codes at $(12, 9, 6)$:

$$
2\,A_4^{\mathrm{GC,RC}}(12, 9, 6) \le 42 < 44 = A_4^{\mathrm{GC}}(12, 9, 6),
$$

cutting **$-2$ RC pairs** below the raw $S(12, 6)$ Delsarte LP ceiling ($\lfloor 46.588 / 2 \rfloor = 23$) and **$-1$ RC pair** below naive halving of sibling `#809`'s exact ordinary value $\lfloor A_4^{\mathrm{GC}}(12, 9, 6) / 2 \rfloor = 22$, narrowing the open interval from $[12, 23]$ (width $11$) to $[14, 21]$ (width $7$, achieving $14 / 21 = 66.67\%$ of the certified upper bound). The exact value of $A_4^{\mathrm{GC,RC}}(12, 9, 6)$ remains open.

---

## Scope, uniqueness, and cell selection

All $165$ open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#956 (mrcoven94-156, A_4^{GC,RC}(19, 13, 9))` were audited live on December 15, 2026 via GraphQL across every PR's `README.md`. Exactly eight open PRs address length $n = 12$—sibling `#809 (mrcoven94-112)` closes ordinary constant-GC $A_4^{\mathrm{GC}}(12, 9, 6) = 44$ (without reverse-complement), `#808 (mrcoven94-111)` covers $A_4^{\mathrm{GC,RC}}(12, 7, 6) \ge 124$, `#826`/`#830`/`#745` cover RC at $d = 5, 4, 3$, and `#812`/`#819`/`#823` cover ordinary GC at $d = 5, 4, 3$—leaving **zero open PRs** on reverse-complement $A_4^{\mathrm{GC,RC}}(12, 9, 6)$. In [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json), there are zero entries for $A_4^{\mathrm{GC,RC}}(12, 9, 6)$ (only `GC_n12_d9`, `GCRC_n12_d8`, and `GCRC_n12_d7` exist at $n = 12$). Across [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`12 v`), [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) (`12`), and [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) (`12`), the best published reverse-complement lower bound at $(12, 9, 6)$ stood unchanged at $12$.

---

## Lower-bound construction: Mirror-preserving $\mathbb{Z}_6$ orbit union

### 1. Group action and four explicit generator seeds
Define the coordinate permutation $\pi \in S_{12}$ sending old coordinate $i$ to $\pi(i)$ via
```text
PI = (1, 2, 3, 4, 5, 0, 11, 6, 7, 8, 9, 10)
```
i.e., the product of two mirror-paired $6$-cycles $\pi = (0\ 1\ 2\ 3\ 4\ 5)(11\ 10\ 9\ 8\ 7\ 6)$. Because $\pi(11 - i) = 11 - \pi(i)$ for all $i \in \{0, \dots, 11\}$, $\pi$ **commutes identically with Watson–Crick reverse complement**: $\pi(\mathrm{rc}(w)) = \mathrm{rc}(\pi(w))$. Consequently $\langle \pi, \mathrm{rc} \rangle \cong \mathbb{Z}_6 \times \mathbb{Z}_2$ acts on $S(12, 6)$ by Hamming isometries preserving constant GC weight $6$ and reverse-complement pairing.

Expanding **four explicit generator seeds** under $\langle \pi, \mathrm{rc} \rangle$ yields four pairwise disjoint orbits totaling **$6 + 6 + 1 + 1 = 14$ canonical RC pairs ($28$ distinct words)**:

| Seed word $w_0$ | Structural form | RC pairs | Closure words | $d_H(w_0, \mathrm{rc}(w_0))$ |
| --- | --- | ---: | ---: | ---: |
| `AACCTTTCACGC` | Free $\mathbb{Z}_6$ orbit | 6 | 12 | 12 |
| `AATAGGACCGAG` | Free $\mathbb{Z}_6$ orbit | 6 | 12 | 10 |
| `ACACACTGTGTG` | $(\mathrm{AC})^3(\mathrm{TG})^3$, satisfies $\pi(w_0) = \mathrm{rc}(w_0)$ | 1 | 2 | 12 |
| `CCCCCCAAAAAA` | $\mathrm{C}^6\mathrm{A}^6$, fixed by $\pi$, $\mathrm{rc}(w_0) = \mathrm{T}^6\mathrm{G}^6$ | 1 | 2 | 12 |
| **Total** | **4 disjoint $\langle \pi, \mathrm{rc} \rangle$-orbits** | **14** | **28** | **min 10** |

The $14$ sorted canonical representatives ($\min(w, \mathrm{rc}(w))$) are:
```text
AACCTTTCACGC  AATAGGACCGAG  ACACACTGTGTG  ACCTTACTCACG  AGCGTGAGGTTA  AGGAATGAGACC  ATAGGAGACCGA
CCCCCCAAAAAA  CCTTAAGCTCAC  CGGTCTTTCCTA  CTTAACCGCTCA  GAATAGCCGAGA  GAGCGTGGTTAA  GGAATACGAGAC
```

### 2. Optimality and ambient maximality checks (offline C++20 verification)
- **Exact global $\mathbb{Z}_6$ optimum**: Exhaustive enumeration of all $3{,}784{,}704$ words in $S(12, 6)$ partitions the space into $3{,}502$ internally valid $\langle \pi, \mathrm{rc} \rangle$-orbits (`10,214` compatibility edges at $d \ge 9$), on which exact branch-and-bound maximum-weight clique search proved $14$ is the exact global maximum for $\mathbb{Z}_6$-invariant `RC(12, 9, 6)` codes.
- **100% ambient maximality in $S(12, 6)$**: An independent zero-assumption C++20 exhaustive scan across all $\binom{12}{6} 2^{12} = 3{,}784{,}704$ words of $S(12, 6)$ ($1{,}280$ self-RC fixed points plus $1{,}891{,}712$ distinct non-fixed RC pairs) confirmed **zero** surviving compatible RC pairs remain anywhere in $S(12, 6)$ at distance $\ge 9$ from $C \cup \mathrm{rc}(C)$.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{28}{2} = 378$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $14$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{14}{2} = 91$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{14}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–8 | 0 | 0 | 0 | 0 |
| 9 | 0 | 74 | 78 | 304 |
| 10 | 6 | 12 | 6 | 42 |
| 11 | 0 | 2 | 4 | 12 |
| 12 | 8 | 3 | 3 | 20 |
| **Total** | **14** | **91** | **91** | **378** |

Empirical closure collision invariants checked directly on $C \cup \mathrm{rc}(C)$ ($28$ words): $T_1 = 2{,}016$, $T_2 = 1{,}908 = 1{,}680_{\text{non-mirror}} + 228_{\text{mirror}}$, and $W_{\mathrm{tot}} = 12$ Watson–Crick mirror-pair hits (`2 * 6` words at $d_H(w, \mathrm{rc}(w)) = 10$).

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $14$ sorted canonical representatives: `e8efccf387d59d006e7ad687eda21aeca0eac6d60fb2f74527fc93176eb92559`
- $28$ sorted words of $C \cup \mathrm{rc}(C)$: `057c3c34d78ca994fbb47f7b0f4cc0ba48c5faab2c1931135ca99f33d809d99b`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(12, 9, 6) \le 21$

The entire proof uses **exact integer arithmetic only** (`0` floats, `0` floating-point division) and proceeds in three self-contained stages verified inside `run.py`:

### Stage 1: Exact $S(11, 5)$ degree-1 PSD / Cauchy–Schwarz bound ($A_4^{\mathrm{GC}}(11, 9, 5) \le 11$)
On the constant-GC association scheme $S(11, 5)$ ($W = 5$, $W_2 = 6$), every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r \in \{0, \dots, 5\}$ counts GC-to-AT switches, $j \in \{0, \dots, 5 - r\}$ counts shared GC mismatches, and $t \in \{0, \dots, 6 - r\}$ counts shared AT mismatches, with $d_H(x, y) = 2r + j + t$. Combining the three degree-1 PSD kernels with positive integer weights `((0, 0, 1): 2, (0, 1, 0): 11, (1, 0, 0): 11)` yields the exact polynomial identity across all $112$ states $(r, j, t)$ of $S(11, 5)$:

$$
F(r, j, t)
= 2 K^{\mathrm{PSD}}_{0,0,1}(r,j,t) + 11 K^{\mathrm{PSD}}_{0,1,0}(r,j,t) + 11 K^{\mathrm{PSD}}_{1,0,0}(r,j,t)
= 2(30 - 11r) + 11(6 - r - 2t) + 11(5 - r - 2j)
= 181 - 22(2r + j + t).
$$

Each of the three kernels is an explicit Euclidean Gram inner product ($\tfrac{1}{11}\langle \phi_{0,0,1}(x), \phi_{0,0,1}(y)\rangle$ with $\phi_i \in \{6, -5\}$, $\langle \phi_{1,0,0}(x), \phi_{1,0,0}(y)\rangle$ with $\phi_i \in \{\pm 1, 0\}$ on $\{\mathrm{G}, \mathrm{C}\}$, and $\langle \phi_{0,1,0}(x), \phi_{0,1,0}(y)\rangle$ with $\phi_i \in \{\pm 1, 0\}$ on $\{\mathrm{T}, \mathrm{A}\}$), so $\sum_{x, y \in B} F(x, y) \ge 0$ for every code $B \subseteq S(11, 5)$. On all $31$ admissible states with $2r + j + t \ge 9$, $F(r, j, t) \le -17$ while $F(0, 0, 0) = 181$, giving

$$
0 \le m \cdot 181 + m(m - 1)(-17) \implies 17(m - 1) \le 181 \implies m \le 1 + \left\lfloor \frac{181}{17} \right\rfloor = 11
$$

(equivalently, elementary column-count Cauchy–Schwarz gives $17 m \le 198 \implies m \le 11$, refuting $m = 12$ via $17 \cdot 12 = 204 > 198$). By the GC$\leftrightarrow$AT bijection ($\mathrm{A} \leftrightarrow \mathrm{C}$, $\mathrm{T} \leftrightarrow \mathrm{G}$), $A_4^{\mathrm{GC}}(11, 9, 6) = A_4^{\mathrm{GC}}(11, 9, 5) \le 11$.

### Stage 2: One-step Johnson bound and exact column rigidity at $m = 44$
For any constant-GC code $U \subseteq S(12, 6)$ of size $m$ with $d_{\min} \ge 9$, let $c_{i, a} = \#\{x \in U : x_i = a\}$. Deleting coordinate $i$ from the subcode $\{x \in U : x_i = a\}$ yields a code in $S(11, 5)$ (for $a \in \{\mathrm{C}, \mathrm{G}\}$) or $S(11, 6)$ (for $a \in \{\mathrm{A}, \mathrm{T}\}$) of minimum distance $\ge 9$, so $c_{i, a} \le 11$ for all $i \in \{0, \dots, 11\}$ and $a \in \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$. Summing over all $12$ coordinates gives

$$
6m = \sum_{i=0}^{11} (c_{i, \mathrm{C}} + c_{i, \mathrm{G}}) \le 24 \cdot 11 = 264 \implies m \le 44,
$$

certifying $A_4^{\mathrm{GC}}(12, 9, 6) \le 44$ and naive RC halving $A_4^{\mathrm{GC,RC}}(12, 9, 6) \le 22$. Moreover, **if $m = 44$**, both sums $6 \cdot 44 = 264 = 24 \cdot 11$ (for $\{\mathrm{C}, \mathrm{G}\}$ and for $\{\mathrm{A}, \mathrm{T}\}$) attain equality, forcing **$c_{i, a} = 11$ for every $i \in \{0, \dots, 11\}$ and every $a \in \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$**. Therefore the total $1$-coordinate agreements across all $44 \times 43 = 1{,}892$ ordered distinct pairs in $U$ is locked to

$$
T_1 = \sum_{x \ne y \in U} \bigl(12 - d_H(x, y)\bigr) = \sum_{i=0}^{11} \sum_{a \in \{\mathrm{A,C,G,T}\}} 11 \cdot 10 = 12 \cdot 440 = 5{,}280.
$$

### Stage 3: RC Mirror-Pair Collision Obstruction refuting $M = 22$ ($m = 44$)
Suppose for contradiction that an `RC(12, 9, 6)` code $C$ has $M = 22$ pairs, so $U = C \cup \mathrm{rc}(C) \subseteq S(12, 6)$ has $m = 44$ words at pairwise Hamming distance $\ge 9$. Let $T_2 = \sum_{0 \le i < j < 12} \sum_{x \ne y \in U} \mathbf{1}_{x_i = y_i \wedge x_j = y_j} = \sum_{x \ne y \in U} \binom{a(x, y)}{2}$, where $a(x, y) = 12 - d_H(x, y) \in \{0, 1, 2, 3\}$.

1. **Upper cap on $T_2$**: Pointwise on $a \in \{0, 1, 2, 3\}$, $\binom{a}{2} \le a$ (`0 <= 0`, `0 <= 1`, `1 <= 2`, `3 <= 3`), and strictly $\binom{2}{2} = 1 = 2 - 1$ for every self-pair $(x, \mathrm{rc}(x))$ with $d_H(x, \mathrm{rc}(x)) = 10$. Letting $W_{\mathrm{tot}} = \#\{x \in U : d_H(x, \mathrm{rc}(x)) = 10\}$, we obtain
   $$
   T_2 \le T_1 - W_{\mathrm{tot}} \le T_1 = 5{,}280.
   $$
2. **Lower floor on $T_2$**: Partition the $\binom{12}{2} = 66$ unordered coordinate pairs into the **$60$ non-mirror pairs** ($i + j \ne 11$) and the **$6$ mirror pairs** $P_k = \{k, 11 - k\}$ ($k = 0, \dots, 5$):
   - On each of the $60$ non-mirror pairs, distributing $44 = 16 \cdot 2 + 12$ words across $16$ ordered symbol buckets gives by discrete convexity of $c(c - 1)$ at least $4(2 \cdot 1) + 12(3 \cdot 2) = 80$ ordered off-diagonal agreements, totaling $\ge 60 \cdot 80 = 4{,}800$.
   - On each mirror pair $P_k = \{k, 11 - k\}$, a pair $(x_k, x_{11-k})$ contributes $0$ to $d_H(x, \mathrm{rc}(x))$ if it is one of the $4$ Watson–Crick complementary pairs $\{\mathrm{AT}, \mathrm{TA}, \mathrm{CG}, \mathrm{GC}\}$, and contributes $2$ if it is one of the $12$ non-Watson–Crick pairs. Hence $d_H(x, \mathrm{rc}(x))$ is always even; $d_H(x, \mathrm{rc}(x)) \ge 9$ forces $d_H(x, \mathrm{rc}(x)) \in \{10, 12\}$, so **every word $x \in U$ has at most $1$ Watson–Crick mirror pair**. Across all $6$ mirror pairs, exactly $W_{\mathrm{tot}} \in \{0, \dots, 44\}$ word-pair hits fall into the $6 \times 4 = 24$ Watson–Crick buckets, and the remaining $6 \cdot 44 - W_{\mathrm{tot}} = 264 - W_{\mathrm{tot}}$ hits fall into the $6 \times 12 = 72$ non-Watson–Crick buckets.
   - Checking every integer $W_{\mathrm{tot}} \in \{0, \dots, 44\}$ exhaustively in pure integer arithmetic inside `run.py`, the minimum off-diagonal mirror-pair agreements is $\ge 496$ (attained uniquely at $W_{\mathrm{tot}} = 44$: $40$ across the $24$ WC buckets plus $456$ across the $72$ non-WC buckets), giving
     $$
     T_2 \ge 4{,}800 + 496 = 5{,}296 > 5{,}280 \ge T_2
     $$
     (a minimum plain contradiction gap of $+16$ without the $-W_{\mathrm{tot}}$ tightening, and $+60$ across all $W_{\mathrm{tot}} \in \{0, \dots, 44\}$ with $T_2 \le 5{,}280 - W_{\mathrm{tot}}$).

Therefore no $M = 22$ reverse-complement code exists at $(12, 9, 6)$, certifying **$A_4^{\mathrm{GC,RC}}(12, 9, 6) \le 21$**.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $14$ sorted canonical 12-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all group invariants, distance histograms, SHA-256 digests, and the complete three-stage upper-bound proof. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["14", "21"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["14", "21"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 14 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 28
assert all(len(w) == 12 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 6 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) >= 10 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(28) for j in range(i + 1, 28)) == 9
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "e8efccf387d59d006e7ad687eda21aeca0eac6d60fb2f74527fc93176eb92559"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "057c3c34d78ca994fbb47f7b0f4cc0ba48c5faab2c1931135ca99f33d809d99b"

min_off = lambda tot, b: (lambda q, e: (b - e) * q * (q - 1) + e * (q + 1) * q)(*divmod(tot, b))
assert 1 + 181 // 17 == 11 and 24 * 11 // 6 == 44
assert all(60 * min_off(44, 16) + min_off(w, 24) + min_off(264 - w, 72) > 5280 for w in range(45))
print("Verified 14 <= A_4^{GC,RC}(12, 9, 6) <= 21")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `6.033 s` (Run 1, including cold container startup) and `3.610 s` (Run 2); in-container Python runtime `0.3550 s` (`<= 10 s`).
- **Peak RSS**: `16,768 KiB` (`16.38 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `2,714` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs, final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness + `1,891,712`-pair full-$S(12,6)$ ambient maximality audit (`0` survivors), external `shasum -a 256` digest match, static Python AST audit (`0` floats, `0` `ast.Div`, only `{functools, hashlib, json, math}`), explicit Euclidean Gram-matrix PSD check over all `112` $S(11, 5)$ states, and independent ball-placement discrete convexity check over all $W_{\mathrm{tot}} \in \{0, \dots, 44\}$.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it complements sibling length-$12$ PRs `#809 (mrcoven94-112, exact A_4^{GC}(12, 9, 6) = 44)`, `#808 (mrcoven94-111)`, `#812 (mrcoven94-115)`, `#819 (mrcoven94-118)`, `#823 (mrcoven94-122)`, `#826 (mrcoven94-124)`, `#830 (mrcoven94-127)`, and `#745 (mrcoven94-63)`, as well as our prior `dna-codes-constant-gc-content` submissions `#956 (mrcoven94-156)`, `#949 (mrcoven94-155)`, `#943 (mrcoven94-154)`, `#936 (mrcoven94-153)`, `#916 (mrcoven94-152)`, `#900 (mrcoven94-151)`, `#894 (mrcoven94-150)`, `#646 (mrcoven94-16)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
