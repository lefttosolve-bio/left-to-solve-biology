# 108 reverse-complement constant-GC DNA pairs at $(20, 13, 10)$

$$
\boxed{108 \le A_4^{\mathrm{GC,RC}}(20, 13, 10) \le 902}
$$

This submission improves a **single untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(20, 13, 10)$ of length $n = 20$, minimum Hamming distance $d = 13$, and constant GC content $w = 10$ (50% GC)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 13$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 13$ for every $x \in C$).

The explicit witness contains **$108$ sorted canonical 20-letter DNA representatives** ($216$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $10$, exact coordinate balance ($54$ occurrences each of `A`, `C`, `G`, `T` at every one of the $20$ positions across $C \cup \mathrm{rc}(C)$), minimum self-RC distance $14$ across all $108$ pairs $(x, \mathrm{rc}(x))$, and minimum pairwise Hamming distance $13$ across all $\binom{216}{2} = 23{,}220$ unordered pairs in $C \cup \mathrm{rc}(C)$. It achieves a **$+40.26\%$ breakthrough** over every published benchmark while matching **both** the $216$-word lower bound and the halved upper bound of open ordinary constant-GC PR `#799 (mrcoven94-102)` **with full reverse-complement closure**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(20, 13, 10)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`77 v`) | 77 | +31 | +40.2597% |
| [Aboluion–Smith–Perkins (2012), Tables 8–9](https://doi.org/10.1016/j.disc.2011.11.021) | 77 | +31 | +40.2597% |
| [Limbachiya–Rao–Gupta (2016), Table XIII](https://arxiv.org/pdf/1607.00266) | 77 | +31 | +40.2597% |
| Halved [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) ordinary GC ($\lfloor 167 / 2 \rfloor$) | 83 | +25 | +30.1205% |

For comparison, open ordinary constant-GC PR `#799 (mrcoven94-102)` certifies $216 \le A_4^{\mathrm{GC}}(20, 13, 10) \le 1{,}804$ without a reverse-complement constraint; our reverse-complement closure $C \cup \mathrm{rc}(C)$ achieves all $2 \times 108 = 216$ words while additionally satisfying $d_H(x, \mathrm{rc}(y)) \ge 13$ for every $x, y \in C$ (with $d_H(x, \mathrm{rc}(x)) \ge 14$), and our upper bound matches $\lfloor 1{,}804 / 2 \rfloor = 902$.

The upper bound **$A_4^{\mathrm{GC,RC}}(20, 13, 10) \le 902$** follows from the disjoint-union lifting $C \mapsto C \cup \mathrm{rc}(C)$ ($|C \cup \mathrm{rc}(C)| = 2|C|$), 1-step single-coordinate GC Johnson double-counting ($10 |C'| \le 40\, A_4^{\mathrm{GC}}(19, 13, 9)$), and an exact pure-integer association-scheme PSD ($17$ terms) + occupancy ($2$ cells: `(1, 2, 0, 0)` and `(3, 0, 0, 0)`) dual refutation of $m_{\mathrm{sub}} = 452$ on $S(19, 9)$ at $d = 13$. This certifies $A_4^{\mathrm{GC}}(19, 13, 9) \le 451$, hence $A_4^{\mathrm{GC}}(20, 13, 10) \le 4 \times 451 = 1{,}804$ and $A_4^{\mathrm{GC,RC}}(20, 13, 10) \le \lfloor 1{,}804 / 2 \rfloor = 902$—cutting **$-6$ RC pairs** (`-12` words) below raw $S(20, 10)$ Delsarte LP ($\lfloor 1{,}817 / 2 \rfloor = 908$), **$-2$ RC pairs** (`-4` words) below direct $S(20, 10)$ PSD + occupancy ($\lfloor 1{,}808 / 2 \rfloor = 904$), and far tighter than 2-step GC Johnson lifting via $S(18, 8) \le 152$ ($\lfloor 2{,}564 / 2 \rfloor = 1{,}282$). The exact value of $A_4^{\mathrm{GC,RC}}(20, 13, 10)$ remains open.

---

## Scope, uniqueness, and cell selection

All open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#894 (mrcoven94-150)` (including `#894` on reverse-complement $A_4^{\mathrm{GC,RC}}(20, 14, 10)$, `#871 (mrcoven94-145)` on ordinary $A_4^{\mathrm{GC}}(20, 12, 10)$, and `#799 (mrcoven94-102)` on ordinary $A_4^{\mathrm{GC}}(20, 13, 10)$) were audited on December 15, 2026. Zero open PRs claim reverse-complement $A_4^{\mathrm{GC,RC}}(20, 13, 10)$. All 39 entries of [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) have length $n \le 16$.

At length $n = 20, w = 10$, reverse-complement cells $d \in \{5, 6, 7, 8, 9, 10, 11, 12, 14\}$ are already covered by open PRs (`#650`, `#792`, `#677`, `#672`, `#714`, `#701`, `#729`, `#740`, `#894`). Among the remaining untouched cells across $n \in \{12, \dots, 20\}$, replacing the swapped inner block $A_{2,\mathrm{swap}} = \langle \{8, 9\}, \{10, 11\} \rangle$ (which yields $102$ RC pairs $+ 12$ excluded self-RC fixed points, $+32.47\%$) with the $\mathrm{rev}$-symmetric inner pair block $\langle \{8, 11\}, \{9, 10\} \rangle$ shifted by $s_g = \{10, 11\}$ eliminated all $12$ self-RC fixed points and lifted $A_4^{\mathrm{GC,RC}}(20, 13, 10)$ to **$108$ RC pairs (`+40.26%`)**, while fitting all $108$ canonical representatives verbatim in `4,773 B` of stdout and certifying every pair directly in `< 0.2 s` of Python execution inside Docker.

---

## Lower-bound construction: Zero-fixed-point $\mathrm{rev}$-invariant $(20, 2^8, 13)_4$ additive code over $(\mathrm{RM}(1, 4) + \langle ab \rangle) \times \langle \{8, 11\}, \{9, 10\} \rangle$

### 1. Encoding and reverse-complement fixed-point obstruction
Encode each DNA base by two bits $(g, t) \in \mathbb{F}_2^2$ via `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`. Then:
- GC weight is simply $\operatorname{wt}_2(g)$.
- Reverse complement acts as $\mathrm{rc}(g, t) = (\mathrm{rev}(g), \mathrm{rev}(t) \oplus \mathbf{1}^{20})$, where $\mathrm{rev}$ reverses coordinates $i \leftrightarrow 19 - i$.
- Quaternary Hamming distance between $(g_1, t_1)$ and $(g_2, t_2)$ is $\operatorname{wt}_2\big((g_1 \oplus g_2) \mid (t_1 \oplus t_2)\big)$.

For a binary-additive parent code $W_8 = \{(g, f(g)) : g \in W_g\} \subset \mathbb{F}_2^{20} \times \mathbb{F}_2^{20}$ with $f$ linear and $\mathrm{rev}$-equivariant ($f(\mathrm{rev}(g)) = \mathrm{rev}(f(g))$), a shifted coset $(s_g, s_t) + W_8$ is closed under $\mathrm{rc}$ whenever:
$$
s_g \oplus \mathrm{rev}(s_g) \in W_g \qquad\text{and}\qquad s_t \oplus \mathrm{rev}(s_t) \oplus \mathbf{1}^{20} = f\big(s_g \oplus \mathrm{rev}(s_g)\big).
$$
Under this closure condition, a word $(s_g \oplus g, s_t \oplus f(g))$ is a self-reverse-complement fixed point ($w = \mathrm{rc}(w)$) if and only if $g \oplus \mathrm{rev}(g) = s_g \oplus \mathrm{rev}(s_g)$ (together with the matching $t$-equation). Consequently, **choosing $s_g \oplus \mathrm{rev}(s_g) \in W_g \setminus \operatorname{Im}(I + \mathrm{rev})\big|_{W_g}$ guarantees ZERO self-RC fixed points across the entire coset**, so 100% of GC-weight-10 coset words pair cleanly into reverse-complement pairs.

### 2. Prescribing $W_g = (\mathrm{RM}(1, 4) + \langle ab \rangle) \times \langle \{8, 11\}, \{9, 10\} \rangle$ ($p = 2, q = 3$)
Partition the $20$ coordinates into $16$ outer coordinates $\{0,\dots,7\} \cup \{12,\dots,19\}$ and $4$ inner coordinates $\{8, 9, 10, 11\}$:
- **Outer 16 bits**: Index bits $0..7$ by $(0, b, c, d) \in \mathbb{F}_2^4$ and bits $19..12$ by its image under the fixed-point-free affine involution $T(a, b, c, d) = (a \oplus 1, b, d, c)$. Under $\mathrm{rev}$, the $6$-dimensional space $\mathrm{RM}(1, 4) + \langle ab \rangle$ decomposes into $q = 3$ swapped generator pairs (`0xff000` $\leftrightarrow$ `0x000ff` for $a \leftrightarrow 1 \oplus a$, `0x550cc` $\leftrightarrow$ `0x330aa` for $c \leftrightarrow d$, and `0x0f000` $\leftrightarrow$ `0x000f0` for $ab \leftrightarrow (1 \oplus a)b$), with outer weight distribution $A_0 = 1, A_4 = 4, A_8 = 54, A_{12} = 4, A_{16} = 1$ (54 of 64 words at weight 8).
- **Inner 4 bits**: Choose the $p = 2$ $\mathrm{rev}$-symmetric pairs $g_{\mathrm{sym},0} = \{8, 11\} = \texttt{0x00900}$ and $g_{\mathrm{sym},1} = \{9, 10\} = \texttt{0x00600}$. Shifting by $s_g = \{10, 11\} = \texttt{0x00c00}$ maps all $4$ inner vectors to weight $2$ ($\{10, 11\}, \{8, 10\}, \{9, 11\}, \{8, 9\}$), concentrating $54 \times 4 = 216$ of the $256$ coset words ($84.375\%$) at GC weight $10$, while placing
  $$
  s_g \oplus \mathrm{rev}(s_g) = \texttt{0x00c00} \oplus \texttt{0x00300} = \texttt{0x00f00} = g_{\mathrm{sym},0} \oplus g_{\mathrm{sym},1} \in W_g \setminus \operatorname{Im}(I + \mathrm{rev})\big|_{W_g}.
  $$
  Because every element of $\operatorname{Im}(I + \mathrm{rev})\big|_{W_g}$ vanishes on the inner $4$ bits $\{8, 9, 10, 11\}$, the equation $g \oplus \mathrm{rev}(g) = \texttt{0x00f00}$ has **no solution** in $W_g$, eliminating all self-RC fixed points (`self_rc_excluded_count = 0`).

The entire $\mathrm{rev}$-equivariant linear map $f: W_g \to \mathbb{F}_2^{20}$ is specified by **five 20-bit integers**:
- Symmetric generator images (`rev20(f_sym[i]) == f_sym[i]`): `f_sym = (0x6f6f6, 0x9dfb9)`
- Swapped-pair generator images: `f_pair = (0xccdc0, 0x25193, 0x20d2f)`
- Coset shift: `sg = 0x00c00`, `st = 0x0d400` (`st ^ rev20(st) ^ 0xfffff == 0xf294f == f_sym[0] ^ f_sym[1]`).

Every structural invariant below is directly certified from first principles in `run.py`:
- **Parent $(20, 2^8, 13)_4$ weight enumerator** ($256$ codewords, $\mathrm{rev}$-invariant):
  $$
  A_0 = 1,\; A_{13} = 64,\; A_{14} = 48,\; A_{15} = 52,\; A_{16} = 35,\; A_{17} = 32,\; A_{18} = 8,\; A_{19} = 12,\; A_{20} = 4.
  $$
- **Shifted coset GC-weight distribution** on `(sg, st) + W_8`:
  $$
  \text{GC } 2: 4,\quad \text{GC } 6: 16,\quad \text{GC } 10: 216,\quad \text{GC } 14: 16,\quad \text{GC } 18: 4.
  $$
- **Reverse-complement closure, zero self-RC exclusions, and uniform 1-design balance**: All $216$ GC-weight-10 words are closed under $\mathrm{rc}$ with **zero** self-RC fixed points (`self_rc_excluded_count = 0`), partitioning cleanly into **$108$ reverse-complement pairs** ($w < \mathrm{rc}(w)$). Across all $20$ coordinates of $C \cup \mathrm{rc}(C)$, every base `A`, `C`, `G`, `T` appears **exactly $54$ times**, so every one of the $40$ single-coordinate GC-punctured $S(19, 9)$ subcodes has exact size $54$.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{216}{2} = 23{,}220$ unordered pairs in $C \cup \mathrm{rc}(C)$ and all $108$ self-RC pairs $(w, \mathrm{rc}(w))$ (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{108}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–12 | 0 | 0 | 0 | 0 |
| 13 | 0 | 1,528 | 1,384 | 5,824 |
| 14 | 52 | 1,076 | 1,062 | 4,328 |
| 15 | 0 | 1,240 | 1,144 | 4,768 |
| 16 | 40 | 826 | 736 | 3,164 |
| 17 | 0 | 648 | 792 | 2,880 |
| 18 | 0 | 156 | 216 | 744 |
| 19 | 0 | 232 | 328 | 1,120 |
| 20 | 16 | 72 | 116 | 392 |
| **Total** | **108** | **5,778** | **5,778** | **23,220** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`):
- $108$ sorted canonical representatives: `6cbd7f9c34eed68713ec72ed57704530c976c78efbef8967ce4365e80387e86c`
- $216$ sorted words of $C \cup \mathrm{rc}(C)$: `c6bf35c2ee68f8191a6500e8f11564e30be8dd706317b9b1a0237caae2d27ac3`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(20, 13, 10) \le 902$

1. **Disjoint-union RC halving**: Any reverse-complement constant-GC DNA code $C$ of size $K$ at $(20, 13, 10)$ has $d_H(x, \mathrm{rc}(x)) \ge 13 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C' = C \cup \mathrm{rc}(C)$ is an ordinary constant-GC code in $S(20, 10)$ of size $2K$ and minimum Hamming distance $\ge 13$. Thus $2\, A_4^{\mathrm{GC,RC}}(20, 13, 10) \le A_4^{\mathrm{GC}}(20, 13, 10)$.
2. **1-step GC Johnson double-counting**: Each word of $C' \subseteq S(20, 10)$ has exactly $10$ coordinates carrying a base in $\{\mathrm{C}, \mathrm{G}\}$. Deleting coordinate $i \in \{0,\dots,19\}$ from the subcode $C'_{i, b} = \{x \in C' : x_i = b\}$ ($b \in \{\mathrm{C}, \mathrm{G}\}$) yields a constant-GC code in $S(19, 9)$ of minimum distance $\ge 13$, so $|C'_{i, b}| \le A_4^{\mathrm{GC}}(19, 13, 9)$. Summing over all $20 \times 2 = 40$ pairs $(i, b)$ yields
   $$
   10\, |C'| = \sum_{i=0}^{19} \sum_{b \in \{\mathrm{C}, \mathrm{G}\}} |C'_{i, b}| \le 40\, A_4^{\mathrm{GC}}(19, 13, 9) \implies A_4^{\mathrm{GC}}(20, 13, 10) \le 4\, A_4^{\mathrm{GC}}(19, 13, 9).
   $$
3. **Exact pure-integer PSD + occupancy dual refutation on $S(19, 9)$ at $d = 13$**: On the constant-GC association scheme $S(19, 9)$, every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r \in \{0,\dots,9\}$ counts GC-to-AT switches, $j \in \{0,\dots,u\}$ counts mismatches on the $u = 9 - r$ shared GC positions, and $t \in \{0,\dots,v\}$ counts mismatches on the $v = 10 - r$ shared AT positions, with $d_H(x, y) = 2r + j + t$. For any code $D \subseteq S(19, 9)$ of size $m$ and minimum distance $\ge 13$:
   - **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$ with $0 \le a \le 9$, $0 \le b \le 10$, and $0 \le \ell \le \min(9 - a, 10 - b)$,
     $$
     K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}\;
     K_a^{(u)}(j)\, K_b^{(v)}(t)\,
     \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
     $$
     satisfies $\sum_{x, y \in D} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$.
   - **Occupancy-cell discrete convexity**: For each cell signature $(a, b, c, d)$ fixing $a$ exact GC letters, $b$ exact AT letters, $c$ additional shared GC positions, and $d$ additional shared AT positions,
     $$
     K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}
     \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
     $$
     satisfies $\sum_{x, y \in D} K^{\mathrm{cell}}_{a,b,c,d}(x, y) = \sum_\gamma n_\gamma^2 \ge H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where $N_{\mathrm{cell}} = \binom{19}{a}\binom{19-a}{b}\binom{19-a-b}{c}\binom{19-a-b-c}{d} 2^{a+b}$ and $m \binom{9}{a}\binom{10}{b}\binom{9-a}{c}\binom{10-b}{d} = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$).

Combining **$17$ positive integer PSD weights** (`PSD_TERMS`, max weight $120{,}658{,}177$) and **$2$ positive integer occupancy-cell weights** (`CELL_TERMS`: `(1, 2, 0, 0)` with weight $218{,}477{,}309$ and `(3, 0, 0, 0)` with weight $395{,}911{,}437$), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision integer arithmetic over all **$202$ admissible triples** $(r, j, t)$ with $2r + j + t \ge 13$, and additionally checks PSD nonnegativity and occupancy convexity empirically across all $40$ single-coordinate GC-punctured $S(19, 9)$ subcodes of $C \cup \mathrm{rc}(C)$ (each of size $54$). For $m_{\mathrm{sub}} = 452$:
- Diagonal value $S_0 = F(0, 0, 0) = 362{,}879{,}964{,}719$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 13} F(r, j, t) = 1{,}105{,}053{,}820$ (attained at $(r, j, t) = (8, 1, 0)$)
- Guaranteed integer occupancy floor $H = 389{,}291{,}557{,}856{,}940$
- Upper cap $\mathrm{cap} = m_{\mathrm{sub}} S_0 + m_{\mathrm{sub}}(m_{\mathrm{sub}} - 1) U = 389{,}289{,}175{,}367{,}628$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 2{,}382{,}489{,}312 > 0.
  $$

Hence no code of size $m_{\mathrm{sub}} = 452$ (and therefore no code of size $\ge 452$) exists in $S(19, 9)$ at $d = 13$, certifying $A_4^{\mathrm{GC}}(19, 13, 9) \le 451$, $A_4^{\mathrm{GC}}(20, 13, 10) \le 4 \times 451 = 1{,}804$, and $A_4^{\mathrm{GC,RC}}(20, 13, 10) \le \lfloor 1{,}804 / 2 \rfloor = 902$.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $108$ sorted canonical 20-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all distance histograms and the exact upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

Quick standalone verification snippet on stdout:
```python
import hashlib, json

with open("result.txt") as f:
    rec = json.loads(f.readline())
    claim = json.loads(f.readline())

comp = str.maketrans("ACGT", "TGCA")
rc = lambda w: w[::-1].translate(comp)
lb = rec["lower_bound_certificate"]
reps = lb["words"]
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC_RC", 20, 13, 10)
assert len(reps) == rec["lower_bound"] == 108
assert all(len(w) == 20 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 10 and w < rc(w) for w in reps)
assert all(reps[i] < reps[i + 1] for i in range(len(reps) - 1))
assert hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
full = sorted(reps + [rc(w) for w in reps])
assert len(set(full)) == 216
assert hashlib.sha256(("\n".join(full) + "\n").encode("ascii")).hexdigest() == lb["full_216_sorted_sha256"]
assert min(sum(a != b for a, b in zip(w, rc(w))) for w in reps) == 14
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(216) for j in range(i + 1, 216)) == 13
assert claim == {"interval": ["108", "902"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`0.4449 s` / `0.4165 s`** (in-container Python 3.12 `getrusage`: **`0.1804 s`** wall, `0.1358 s` user, `0.0144 s` sys), stdout **`4,773 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,268 KiB` (`16.86 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`ctypes`/`eval`/`exec` references, imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_20_13_10_rc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `108` strictly sorted distinct 20-char `{A, C, G, T}` representatives with exact GC weight `10` and `w < rc(w)`, reconstructed all `216` words of $C \cup \mathrm{rc}(C)$, and brute-forced all `108` self-RC distances and all `23,220` unordered pairs character-by-character (`min_full = 13`, `min_self = 14`, matching `self_rc`, `rep_rep`, `rep_rc_other`, and `full` histograms bit-for-bit).
- **Independent polynomial-Krawtchouk + Hahn-contrast exact-integer UB audit**: parsed ONLY `PSD_TERMS` and `CELL_TERMS` from `run.py` AST plus Docker stdout line 1, evaluated $K_a^{(u)}(j)$ via explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast via factorial-binomial Hahn form (with explicit Hahn dual identity & discrete orthogonality verification across all `10` active $(a, b)$ subspaces / `339` pairs), matching `checked_triples = 202`, `diag`, `max_off`, `cap`, `floor`, `gap = 2,382,489,312 > 0`, 1-step GC Johnson `4 * 451 = 1,804`, and `1,804 // 2 = 902` bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#894 (mrcoven94-150, A_4^{GC,RC}(20, 14, 10))`, `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145, A_4^GC(20, 12, 10))`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142, A_4^GC(20, 10, 10))`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139, A_4^GC(20, 11, 10))`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830`, `#829 (mrcoven94-126, A_4^GC(20, 8, 10))`, `#799 (mrcoven94-102, A_4^GC(20, 13, 10))`, `#792 (mrcoven94-98, A_4^{GC,RC}(20, 6, 10))`, `#774 (mrcoven94-85, A_4^GC(20, 15, 10))`, `#766 (mrcoven94-79, A_4^GC(20, 14, 10))`, `#758 (mrcoven94-72, A_4^GC(20, 9, 10))`, `#740 (mrcoven94-59, A_4^{GC,RC}(20, 12, 10))`, `#729 (mrcoven94-52, A_4^{GC,RC}(20, 11, 10))`, `#714 (A_4^{GC,RC}(20, 9, 10))`, `#701 (mrcoven94-33, A_4^{GC,RC}(20, 10, 10))`, `#677 (mrcoven94-29, A_4^{GC,RC}(20, 7, 10))`, `#672 (A_4^{GC,RC}(20, 8, 10))`, `#650 (mrcoven94-18, A_4^{GC,RC}(20, 5, 10))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, `#443 (Nyovelt-1)`, and `#421 (mrcoven94-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, second table: $A_4^{\mathrm{GC,RC}}(20, 13, 10) \ge 77$; first table: $A_4^{\mathrm{GC}}(20, 13, 10) \ge 167$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Tables 8–9: $A_4^{\mathrm{GC,RC}}(20, 13, 10) \ge 77$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XIII (`77` at RC $(20, 13, 10)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, lengths $n \le 16$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
