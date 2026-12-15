# 156 reverse-complement constant-GC DNA pairs at $(15, 9, 7)$

$$
\boxed{156 \le A_4^{\mathrm{GC,RC}}(15, 9, 7) \le 1{,}020}
$$

This submission improves a **single untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(15, 9, 7)$ of length $n = 15$, minimum Hamming distance $d = 9$, and constant GC content $w = 7$ ($\lfloor n / 2 \rfloor$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 9$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 9$ for every $x \in C$).

The explicit witness contains **$156$ sorted canonical 15-letter DNA representatives** ($312$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $7$, zero self-RC fixed points, minimum self-RC distance $9$ (with all $156$ self-RC distances strictly odd in $\{9, 11, 13, 15\}$), and minimum pairwise Hamming distance $9$ across all $\binom{312}{2} = 48{,}516$ unordered pairs in $C \cup \mathrm{rc}(C)$. It achieves a **$+43.12\%$ breakthrough** (`+47` reverse-complement pairs) over every published RC benchmark, beats halved Gaborit–King / SAMP ordinary GC ($\lfloor 240 / 2 \rfloor = 120$) by $+30.00\%$, achieves all $312$ words of the additive parent code of open ordinary PR `#770 (mrcoven94-82)` **with full reverse-complement closure**, and is exhaustively certified to be **100% maximal under inclusion and 1-exchange-optimal** across all $105{,}431{,}040$ RC pairs ($210{,}862{,}080$ words) of $S(15, 7)$ (every outside RC pair conflicts with at least two RC pairs of the code):

| Benchmark for $A_4^{\mathrm{GC,RC}}(15, 9, 7)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`109 v`) | 109 | +47 | +43.1193% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 109 | +47 | +43.1193% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 109 | +47 | +43.1193% |
| Halved [Gaborit–King (2010) / SAMP (2011)](https://rambutan.umassmed.edu/king/dnacodes.html) ordinary GC ($\lfloor 240 / 2 \rfloor$) | 120 | +36 | +30.0000% |

For comparison, open ordinary constant-GC PR `#770 (mrcoven94-82)` certifies $314 \le A_4^{\mathrm{GC}}(15, 9, 7) \le 2{,}044$ (from a $312$-word binary-additive parent plus a $-4/+6$ word exchange, without a reverse-complement constraint). Our reverse-complement closure $C \cup \mathrm{rc}(C)$ achieves all $2 \times 156 = 312$ words of a 9-dimensional binary-additive parent while additionally satisfying $d_H(x, \mathrm{rc}(y)) \ge 9$ for every $x, y \in C$, and our upper bound **$1{,}020$** strictly tightens even half of `#770`'s direct occupancy-LP bound ($\lfloor 2{,}044 / 2 \rfloor = 1{,}022$) by **$-2$ RC pairs** (`-4` ordinary words).

The upper bound **$A_4^{\mathrm{GC,RC}}(15, 9, 7) \le 1{,}020$** follows from disjoint-union RC lifting $C \mapsto C \cup \mathrm{rc}(C)$ ($|C \cup \mathrm{rc}(C)| = 2|C|$), 1-step single-coordinate GC Johnson double-counting ($7 |C'| \le 30\, A_4^{\mathrm{GC}}(14, 9, 6)$), and an exact pure-integer association-scheme PSD ($16$ terms) + occupancy ($3$ cells: `(0, 3, 0, 0)`, `(2, 1, 0, 0)`, and `(3, 0, 0, 0)`) dual refutation of $m_{\mathrm{sub}} = 477$ on $S(14, 6)$ at $d = 9$ over all $105$ admissible $(r, j, t)$ triples with $2r + j + t \ge 9$. This certifies $A_4^{\mathrm{GC}}(14, 9, 6) \le 476$, hence $A_4^{\mathrm{GC}}(15, 9, 7) \le \lfloor 30 \times 476 / 7 \rfloor = 2{,}040$ and $A_4^{\mathrm{GC,RC}}(15, 9, 7) \le \lfloor 2{,}040 / 2 \rfloor = 1{,}020$—cutting **$-15$ RC pairs** below raw $S(15, 7)$ Delsarte LP ($\lfloor 2{,}070.17 / 2 \rfloor = 1{,}035$), **$-11$ RC pairs** below 1-step AT-Johnson from $S(14, 7) \le 550$ ($\lfloor 30 \times 550 / 16 \rfloor = 1{,}031$), and **$-2$ RC pairs** below halved direct $S(15, 7)$ PSD + occupancy ($\lfloor 2{,}044 / 2 \rfloor = 1{,}022$). The exact value of $A_4^{\mathrm{GC,RC}}(15, 9, 7)$ remains open.

---

## Scope, uniqueness, and cell selection

All $160$ open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#900 (mrcoven94-151)` were audited on December 15, 2026. At length $n = 15, w = 7$, reverse-complement cells $d \in \{3, 4, 5, 6, 7, 8\}$ are covered by `#705`, `#727`, `#702`, `#720`, `#803`, and `#738`, while ordinary constant-GC cells $d \in \{3, 5, 6, 9, 10, 12\}$ are covered by `#791`, `#785`, `#750`, `#770`, `#776`, and `#480`/`#371`. Zero open PRs claim reverse-complement $A_4^{\mathrm{GC,RC}}(15, 9, 7)$. In [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json), the sole length-15 entry is `GCRC_n15_d8` (`0` entries at $(15, 9, 7)$). In Mikhail Levit's transcription comparison of [Gaborit–King (2010)](https://rambutan.umassmed.edu/king/dnacodes.html) against [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021), the only length-15 increases are at $d = 6$ ($6{,}634 \to 6{,}648$) and $d = 8$ ($347 \to 410$), leaving $(15, 9, 7)$ unchanged at $109$ across GK (2010), ASP (2012), and Limbachiya–Rao–Gupta (2016, Table XII).

---

## Lower-bound construction: Dihedral $S_3$-invariant binary-additive $(15, 2^9, 9)_4$ code with rank-8 GC projection

### 1. Dihedral $S_3 = \langle R, T \rangle$ action and zero-fixed-point RC closure
Encode each base by two bits $(g, t) \in \mathbb{F}_2^2$ via `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`, so GC weight is $\operatorname{wt}_2(g)$, reverse complement acts as $\mathrm{rc}(g, t) = (\mathrm{rev}(g), \mathrm{rev}(t) \oplus \mathbf{1}^{15})$, and quaternary Hamming distance is $\operatorname{wt}_2((g_1 \oplus g_2) \mid (t_1 \oplus t_2))$.

On the 9-bit message space $\mathbb{F}_2^9$, define the dihedral group $S_3 = \langle R, T \rangle$ ($R^3 = I$, $T^2 = I$, $T R T = R^2$) by decomposing $\mathbb{F}_2^9$ into three 2-bit $S_3$-blocks $(b_{2j}, b_{2j+1})$ ($j = 0, 1, 2$), one $R$-fixed / $T$-swapped pair $(b_6, b_7)$, and one $(R, T)$-fixed bit $b_8$:
- $R$ sends $(b_{2j}, b_{2j+1}) \mapsto (b_{2j+1}, b_{2j} \oplus b_{2j+1})$ on $j \in \{0, 1, 2\}$ and fixes bits $6, 7, 8$.
- $T$ swaps $(b_{2j}, b_{2j+1})$ for $j \in \{0, 1, 2, 3\}$ and fixes bit $8$, so $T^\top = T$ ($\langle Tx, y \rangle = \langle x, Ty \rangle$).

For column functionals $(g_i, t_i) \in \mathbb{F}_2^9 \times \mathbb{F}_2^9$ and offset bits $(\mathrm{og}_i, \mathrm{ot}_i) \in \mathbb{F}_2^2$ ($i = 0, \dots, 14$), define $G_i(m) = \langle m, g_i \rangle \oplus \mathrm{og}_i$ and $L_i(m) = \langle m, t_i \rangle \oplus \mathrm{ot}_i$. Fix the shift $c = 256 = e_8 \in \mathrm{Fix}(T) \setminus \mathrm{Im}(I + T)$. Imposing the mirror invariants:
$$
g_{14 - i} = T(g_i),\quad t_{14 - i} = T(t_i),\quad \mathrm{og}_i \oplus \mathrm{og}_{14 - i} = \langle c, g_i \rangle,\quad \mathrm{ot}_i \oplus \mathrm{ot}_{14 - i} = \langle c, t_i \rangle \oplus 1 \qquad (0 \le i \le 6),
$$
together with $T(g_7) = g_7$, $T(t_7) = t_7$, $\langle c, g_7 \rangle = 0$, and $\langle c, t_7 \rangle = 1$ at the center position $i = 7$, yields the exact algebraic identity
$$
\mathrm{rc}\big(w(m)\big) = w\big(T(m) \oplus c\big) \qquad \forall m \in \mathbb{F}_2^9.
$$
Because $c = e_8 \notin \mathrm{Im}(I + T)$ (every element of $\mathrm{Im}(I + T)$ has bit $8$ equal to $0$), the equation $(I + T)(m) = c$ has **no solution** in $\mathbb{F}_2^9$. Hence **every** codeword $w(m)$ is distinct from $\mathrm{rc}(w(m))$ (zero self-RC fixed points), and its self-RC distance equals $\operatorname{wt}_4(m \oplus T(m) \oplus c) \ge 9$ automatically.

### 2. Compact 3-orbit specification (six 9-bit integers)
Partitioning the $15$ coordinates as $15 = 6 + 6 + 3$ under $S_3 = \langle R, T \rangle$ determines the entire $512$-word parent code from just three coordinate planes (six 9-bit integers) with $\mathrm{og}_0 = \dots = \mathrm{og}_6 = 0$, $\mathrm{og}_7 = 1$, and all fifteen low-bit offsets $\mathrm{ot}_i = 0$:
- **Orbit 0 (size 6, positions $\{0, 1, 2\} \leftrightarrow \{14, 13, 12\}$)**: generated by $(g_0, t_0) = (416, 438)$ under $\langle R, T \rangle$.
- **Orbit 1 (size 6, positions $\{3, 4, 5\} \leftrightarrow \{11, 10, 9\}$)**: generated by $(g_3, t_3) = (383, 274)$ under $\langle R, T \rangle$.
- **Orbit 2 (size 3, center position $7$ + mirror pair $\{6, 8\}$)**: generated by the $T$-fixed center plane $(g_7, t_7) = (12, 499)$ with $(g_6, t_6) = (R g_7, R t_7) = (4, 465)$ and $(g_8, t_8) = (R^2 g_7, R^2 t_7) = (T g_6, T t_6) = (8, 482)$.

Expanded column functionals (`g_col`, `t_col`) and offsets (`og`, `ot`):
```text
g_col = [416, 432, 400, 383, 341, 362,   4,  12,   8, 405, 426, 447, 352, 368, 336]
t_col = [438, 411, 429, 274, 291, 305, 465, 499, 482, 306, 275, 289, 350, 359, 377]
og    = [  0,   0,   0,   0,   0,   0,   0,   1,   0,   1,   1,   1,   1,   1,   1]
ot    = [  0,   0,   0,   0,   0,   0,   0,   0,   0,   0,   0,   0,   0,   0,   0]
```

Every structural invariant below is directly certified from first principles in `run.py`:
- **Zero total GC column sum**: $\bigoplus_{i=0}^{14} g_i = 0$ with $\sum_i \mathrm{og}_i = 7 \equiv 1 \pmod 2$, forcing **all $512$ parent words to have odd GC weight**.
- **Rank-8 GC projection with weight-9 pure-low kernel**: $\dim(W_g) = 8$ ($256$ distinct GC masks) with 1-dimensional pure-low kernel $K_t = \langle (0, \texttt{0x0ff8}) \rangle$ (message $m = 448$, symmetric center 9-bit support $\{3, \dots, 11\}$ of weight $9$), concentrating $312 / 512 = 60.9375\%$ of the code at GC weight $7$ (over $3.1\times$ the binomial layer density $\binom{15}{7} / 2^{15} = 19.64\%$):
  $$
  \text{GC } 3: 36,\quad \text{GC } 5: 12,\quad \text{GC } 7: 312,\quad \text{GC } 9: 104,\quad \text{GC } 11: 36,\quad \text{GC } 13: 12.
  $$
- **Parent $(15, 2^9, 9)_4$ weight enumerator** ($512$ codewords, $S_3$-invariant):
  $$
  A_0 = 1,\; A_9 = 83,\; A_{10} = 105,\; A_{11} = 105,\; A_{12} = 79,\; A_{13} = 93,\; A_{14} = 39,\; A_{15} = 7.
  $$
- **Exact RC closure and maximality**: All $312$ GC-weight-7 words partition cleanly into **$156$ canonical reverse-complement pairs** ($w < \mathrm{rc}(w)$) with `self_rc_excluded_count = 0`. An independent C++20 exhaustive scan across all $105{,}431{,}040$ RC pairs ($210{,}862{,}080$ words) of $S(15, 7)$ confirmed **`0` outside RC pairs with `0` conflicts and `0` outside RC pairs with `1` conflict** (`125` with `2` conflicts), proving that the 156-pair code is maximal under inclusion and 1-exchange-optimal.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{312}{2} = 48{,}516$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $156$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{156}{2} = 12{,}090$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{156}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–8 | 0 | 0 | 0 | 0 |
| 9 | 32 | 2,396 | 1,962 | 8,748 |
| 10 | 0 | 2,688 | 2,274 | 9,924 |
| 11 | 52 | 2,550 | 2,566 | 10,284 |
| 12 | 0 | 1,704 | 1,746 | 6,900 |
| 13 | 32 | 1,912 | 2,278 | 8,412 |
| 14 | 0 | 654 | 1,104 | 3,516 |
| 15 | 40 | 186 | 160 | 732 |
| **Total** | **156** | **12,090** | **12,090** | **48,516** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`):
- $156$ sorted canonical representatives: `319233c421267bd6de7ddc60cf0d70d4e2b0e419c6e397567f899e52ae37be39`
- $312$ sorted words of $C \cup \mathrm{rc}(C)$: `5e61580408ecc527ff970bd47d3eb4b3a9aac48ce4dd058fe7a86a8cc01be407`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(15, 9, 7) \le 1{,}020$

1. **Disjoint-union RC halving**: Any reverse-complement constant-GC DNA code $C$ of size $K$ at $(15, 9, 7)$ has $d_H(x, \mathrm{rc}(x)) \ge 9 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C' = C \cup \mathrm{rc}(C)$ is an ordinary constant-GC code in $S(15, 7)$ of size $2K$ and minimum Hamming distance $\ge 9$. Thus $2\, A_4^{\mathrm{GC,RC}}(15, 9, 7) \le A_4^{\mathrm{GC}}(15, 9, 7)$.
2. **1-step GC Johnson double-counting**: Each word of $C' \subseteq S(15, 7)$ has exactly $7$ coordinates carrying a base in $\{\mathrm{C}, \mathrm{G}\}$. Deleting coordinate $i \in \{0, \dots, 14\}$ from the subcode $C'_{i, b} = \{x \in C' : x_i = b\}$ ($b \in \{\mathrm{C}, \mathrm{G}\}$) yields a constant-GC code in $S(14, 6)$ of minimum distance $\ge 9$, so $|C'_{i, b}| \le A_4^{\mathrm{GC}}(14, 9, 6)$. Summing over all $15 \times 2 = 30$ pairs $(i, b)$ yields
   $$
   7\, |C'| = \sum_{i=0}^{14} \sum_{b \in \{\mathrm{C}, \mathrm{G}\}} |C'_{i, b}| \le 30\, A_4^{\mathrm{GC}}(14, 9, 6) \implies A_4^{\mathrm{GC}}(15, 9, 7) \le \left\lfloor \frac{30\, A_4^{\mathrm{GC}}(14, 9, 6)}{7} \right\rfloor.
   $$
3. **Exact pure-integer PSD + occupancy dual refutation on $S(14, 6)$ at $d = 9$**: On the constant-GC association scheme $S(14, 6)$, every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r \in \{0, \dots, 6\}$ counts GC-to-AT switches, $j \in \{0, \dots, u\}$ counts mismatches on the $u = 6 - r$ shared GC positions, and $t \in \{0, \dots, v\}$ counts mismatches on the $v = 8 - r$ shared AT positions, with $d_H(x, y) = 2r + j + t$. For any code $D \subseteq S(14, 6)$ of size $m$ and minimum distance $\ge 9$:
   - **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$ with $0 \le a \le 6$, $0 \le b \le 8$, and $0 \le \ell \le \min(6 - a, 8 - b)$,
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
     satisfies $\sum_{x, y \in D} K^{\mathrm{cell}}_{a,b,c,d}(x, y) = \sum_\gamma n_\gamma^2 \ge H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where $N_{\mathrm{cell}} = \binom{14}{a}\binom{14-a}{b}\binom{14-a-b}{c}\binom{14-a-b-c}{d} 2^{a+b}$ and $m \binom{6}{a}\binom{8}{b}\binom{6-a}{c}\binom{8-b}{d} = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$).

Combining **$16$ positive integer PSD weights** (`PSD_TERMS`, max weight $4{,}403{,}653$) and **$3$ positive integer occupancy-cell weights** (`CELL_TERMS`: `(0, 3, 0, 0)` with weight $9{,}417{,}493$, `(2, 1, 0, 0)` with weight $6{,}437{,}828$, and `(3, 0, 0, 0)` with weight $17{,}167{,}541$), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision integer arithmetic over all **$105$ admissible triples** $(r, j, t)$ with $2r + j + t \ge 9$, and additionally verifies PSD nonnegativity and occupancy convexity empirically across all $30$ single-coordinate GC-punctured $S(14, 6)$ subcodes of $C \cup \mathrm{rc}(C)$ (sizes in $[52, 80]$, total $2{,}184 = 7 \times 312$). For $m_{\mathrm{sub}} = 477$:
- Diagonal value $S_0 = F(0, 0, 0) = 4{,}031{,}989{,}104$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 9} F(r, j, t) = 14{,}798{,}634$ (attained at $(r, j, t) = (6, 0, 1)$)
- Guaranteed integer occupancy floor $H = 5{,}286{,}450{,}881{,}364$
- Upper cap $\mathrm{cap} = m_{\mathrm{sub}} S_0 + m_{\mathrm{sub}}(m_{\mathrm{sub}} - 1) U = 5{,}283{,}318{,}249{,}576$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 3{,}132{,}631{,}788 > 0.
  $$

Hence no code of size $m_{\mathrm{sub}} = 477$ (and therefore no code of size $\ge 477$) exists in $S(14, 6)$ at $d = 9$, certifying $A_4^{\mathrm{GC}}(14, 9, 6) \le 476$, $A_4^{\mathrm{GC}}(15, 9, 7) \le 30 \times 476 / 7 = 2{,}040$, and $A_4^{\mathrm{GC,RC}}(15, 9, 7) \le 2{,}040 / 2 = 1{,}020$.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $156$ sorted canonical 15-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all distance histograms and the exact upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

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
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC_RC", 15, 9, 7)
assert len(reps) == rec["lower_bound"] == 156
assert all(len(w) == 15 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 7 and w < rc(w) for w in reps)
assert all(reps[i] < reps[i + 1] for i in range(len(reps) - 1))
assert hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
full = sorted(reps + [rc(w) for w in reps])
assert len(set(full)) == 312
assert hashlib.sha256(("\n".join(full) + "\n").encode("ascii")).hexdigest() == lb["full_312_sorted_sha256"]
assert min(sum(a != b for a, b in zip(w, rc(w))) for w in reps) == 9
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(312) for j in range(i + 1, 312)) == 9
assert claim == {"interval": ["156", "1020"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`0.7464 s` / `0.7613 s`** (in-container Python 3.12 `getrusage`: **`0.3237 s`** wall, `0.1473 s` user, `0.0124 s` sys), stdout **`5,182 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,408 KiB` (`17.00 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`ctypes`/`eval`/`exec` references, `0` warnings, imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_15_9_7_rc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `156` strictly sorted distinct 15-char `{A, C, G, T}` representatives with exact GC weight `7` and `w < rc(w)`, reconstructed all `312` words of $C \cup \mathrm{rc}(C)$, brute-forced all `156` self-RC distances and all `48,516` unordered pairs character-by-character (`min_full = 9`, `min_self = 9`, matching `self_rc`, `rep_rep`, `rep_rc_other`, and `full` histograms and `shasum -a 256` digests bit-for-bit), and exhaustively scanned all `105,431,040` RC pairs of $S(15, 7)$ (`k0 = 0`, `k1 = 0`, `k2 = 125`).
- **Independent polynomial-Krawtchouk + Hahn-contrast exact-integer UB audit (`audit_ub_15_9_7.py`)**: parsed ONLY `PSD_TERMS` and `CELL_TERMS` from `run.py` AST plus Docker Run 1 stdout line 1, evaluated $K_a^{(u)}(j)$ via explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast via factorial-binomial Hahn form (with explicit discrete Hahn orthogonality verification across all `9` active $(a, b)$ subspaces / `198` pairs), matching `checked_triples = 105`, `max_off_state = [6, 0, 1]`, `diag`, `max_off`, `cap`, `floor`, `gap = 3,132,631,788 > 0`, 1-step GC Johnson `30 * 476 // 7 = 2,040`, and `2,040 // 2 = 1,020` bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#900 (mrcoven94-151, A_4^{GC,RC}(20, 13, 10))`, `#894 (mrcoven94-150, A_4^{GC,RC}(20, 14, 10))`, `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145)`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142)`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139)`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830`, `#829 (mrcoven94-126)`, `#803 (mrcoven94-106, A_4^{GC,RC}(15, 7, 7))`, `#799 (mrcoven94-102)`, `#796 (mrcoven94-100, A_4^GC(14, 9, 7))`, `#791 (mrcoven94-97, A_4^GC(15, 3, 7))`, `#785 (mrcoven94-93, A_4^GC(15, 5, 7))`, `#776 (mrcoven94-86, A_4^GC(15, 10, 7))`, `#770 (mrcoven94-82, A_4^GC(15, 9, 7))`, `#750 (mrcoven94-67, A_4^GC(15, 6, 7))`, `#738 (mrcoven94-57, A_4^{GC,RC}(15, 8, 7))`, `#727 (mrcoven94-50, A_4^{GC,RC}(15, 4, 7))`, `#720 (mrcoven94-46, A_4^{GC,RC}(15, 6, 7))`, `#705 (mrcoven94-36, A_4^{GC,RC}(15, 3, 7))`, `#702 (mrcoven94-34, A_4^{GC,RC}(15, 5, 7))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#480 (faisven22-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, second table: $A_4^{\mathrm{GC,RC}}(15, 9, 7) \ge 109$; first table: $A_4^{\mathrm{GC}}(15, 9, 7) \ge 240$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Table 8: $A_4^{\mathrm{GC,RC}}(15, 9, 7) \ge 109$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XII (`109` at RC $(15, 9, 7)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, single length-15 record `GCRC_n15_d8`).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
