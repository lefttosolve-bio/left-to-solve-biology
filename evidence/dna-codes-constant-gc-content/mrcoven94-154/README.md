# 42 reverse-complement constant-GC DNA pairs at $(17, 12, 8)$

$$
\boxed{42 \le A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112}
$$

This submission improves a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ of length $n = 17$, minimum Hamming distance $d = 12$, and constant GC content $w = 8$ ($\lfloor n / 2 \rfloor$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 12$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 12$ for every $x \in C$).

The explicit witness is a **pure-algebraic 4-distance code** containing **$42$ sorted canonical 17-letter DNA representatives** ($84$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $8$, zero self-RC fixed points, constant self-RC distance $13$ across all $42$ pairs (exceeding $d = 12$), and unordered pairwise Hamming distances lying strictly in $\{12, 13, 16, 17\}$ (zero pairs at $d = 14$ or $d = 15$) across all $\binom{84}{2} = 3{,}486$ unordered pairs in $C \cup \mathrm{rc}(C)$. It achieves a **$+40.00\%$ breakthrough** (`+12` reverse-complement pairs) over every published benchmark, with **zero open PRs on either ordinary $A_4^{\mathrm{GC}}(17, 12, 8)$ or reverse-complement $A_4^{\mathrm{GC,RC}}(17, 12, 8)$** and **zero entries in `owhs/DNA_GC_codes_2026`**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`30 c`) | 30 | +12 | +40.0000% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 30 | +12 | +40.0000% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 30 | +12 | +40.0000% |

The upper bound **$A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$** combines a **1-step GC-Johnson reduction** from $S(17, 8)$ to $S(16, 7)$ at $d = 12$ with an **ultra-compact 6-term pure-integer PSD + occupancy dual certificate** (`3` degree-$\le 2$ PSD modes with weights `1, 32, 476` plus `3` degree-2 occupancy cells with weights `56, 805, 1355`) refuting $m = 54$ in $S(16, 7)$ over all $97$ admissible $(r, j, t)$ triples with $2r + j + t \ge 12$. This certifies $A_4^{\mathrm{GC}}(16, 12, 7) \le 53$, hence $A_4^{\mathrm{GC}}(17, 12, 8) \le \lfloor 34 \times 53 / 8 \rfloor = 225$, and by disjoint-union RC halving $A_4^{\mathrm{GC,RC}}(17, 12, 8) \le \lfloor 225 / 2 \rfloor = 112$—cutting **$-6$ RC pairs** (`-11` ordinary words) below the raw $S(17, 8)$ Delsarte LP ceiling ($\lfloor 236 / 2 \rfloor = 118$) and **$-1$ RC pair** below the direct $S(17, 8)$ occupancy-LP ceiling ($\lfloor 226 / 2 \rfloor = 113$). The exact value of $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ remains open.

---

## Scope, uniqueness, and cell selection

All $162$ open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#936 (mrcoven94-153)` were audited live on December 15, 2026. At length $n = 17, w = 8$, reverse-complement cells $d \in \{3, 4, 5, 6, 7, 8, 9, 10\}$ are covered by `#668`, `#680`, `#614`, `#664`, `#662`, `#739`, `#719`, and `#728`, while ordinary constant-GC cells $d \in \{5, 6, 7, 9, 10, 11\}$ are covered by `#779`, `#773`, `#768`, `#764`, `#749`, and `#744`. Zero open PRs claim either reverse-complement $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ or ordinary $A_4^{\mathrm{GC}}(17, 12, 8)$. In [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json), there are zero length-17 entries (`0` entries at $(17, 12, 8)$). In Mikhail Levit's transcription comparison of [Gaborit–King (2010)](https://rambutan.umassmed.edu/king/dnacodes.html) against [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021), the only length-17 increases are at $d = 5$ ($97{,}450 \to 97{,}520$) and $d = 11$ ($62 \to 68$), leaving $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ unchanged at $30$ across GK (2010), ASP (2012), and Limbachiya–Rao–Gupta (2016, Table XII).

---

## Lower-bound construction: Two-coset $Q_{256} \subset \mathrm{RM}_4(2, 2)$ elliptic-quadric ovoid + parity-skewed conic shift

### 1. Parabolic $AG(2, 4)$ mirror pairing and $\mathrm{RM}_4(2, 2)$ conic geometry
Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega + 1 = 0$, encoded as integers `0, 1, 2, 3`. Place the $16$ outer coordinates $j \in \{0, \dots, 7, 9, \dots, 16\}$ on the affine plane $AG(2, 4) = \mathbb{F}_4^2$ in $8$ parabolic mirror pairs under the fixed-point-free involution $(a, b) \mapsto (a + 1, b)$ of $\mathrm{PGL}_2(\mathbb{F}_{16})$:
$$
(j, 16 - j) \longleftrightarrow \{(a, b),\; (a + 1, b)\}, \qquad b \in \mathbb{F}_4,\; a \in \{0, \omega\},
$$
leaving center coordinate $j = 8$ as the fixed point $P_\infty$ of the elliptic-quadric ovoid $Q^-(3, 4) = \{P_\infty\} \cup \{(1 : a : b : a^2 + ab + \omega b^2)\}$ in $PG(3, 4)$.

Encode each DNA base by $(g, t) \in \mathbb{F}_2^2$ via `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`, so complement flips $t \mapsto t \oplus 1$ while preserving $g$. For mirror pair $i \in \{0, \dots, 7\}$, apply the $\mathbb{F}_2$-linear symbol map indexed by `R_MAP = (2, 1, 2, 0, 1, 0, 0, 0)` (selecting bit $r_i \in \{b_0, b_1, b_0 \oplus b_1\}$ as the GC bit $g$ and bit $(r_i + 1) \bmod 3$ as $t$) together with zero GC offset (`og = 0`) and right-half low-bit complement mask `B_OFF = 0x55550000`. Under this map, outer-16 reverse complement $\mathrm{rc}_{16}$ acts strictly as the parabolic involution $(a, b) \mapsto (a + 1, b)$ on $\mathrm{RM}_4(2, 2) = \mathrm{span}_{\mathbb{F}_4}\{1, a, b, a^2, ab, b^2\} = [16, 6, 8]_4$.

### 2. Base ovoid hyperplane $H_0$ ($36$ pairs) + parity-skewed conic coset $H_1$ ($+6$ pairs)
1. **Base hyperplane $H_0 \subset Q^-(3, 4)$ ($128$ outer-16 words = $64$ RC orbits $\to 36$ pairs)**:
   Evaluate the elliptic-quadric ovoid $[17, 4, 12]_4$ (verified weight enumerator $A_0 = 1, A_{12} = 204, A_{16} = 51$) on $AG(2, 4)$ restricted to the hyperplane $c_3 \in \{\omega, \omega^2\}$:
   $$
   f(a, b) = c_0 + c_1 a + c_2 b + c_3 (a^2 + ab + \omega b^2), \qquad c_0, c_1, c_2 \in \mathbb{F}_4,\; c_3 \in \{\omega, \omega^2\}.
   $$
   Every codeword has $\mathrm{rc}_{16}(x) \neq x$ with exact self-RC outer-16 distance $12$. Its $64$ outer-16 RC orbits have GC-weight histogram `4:4, 5:5, 7:12, 8:24, 9:10, 11:4, 12:4, 13:1`, contributing **$36$ RC orbits** (`12` at $\mathrm{gc}_{16} = 7$ and `24` at $\mathrm{gc}_{16} = 8$).
2. **Shifted conic coset $H_1 = \delta_1 + H_0 \subset \mathrm{RM}_4(2, 2)$ ($+6$ pairs)**:
   Shift $H_0$ by the explicit degree-2 conic
   $$
   f_{\delta_1}(a, b) = 1 + \omega^2 a + \omega^2 b + \omega a^2 + \omega^2 b^2 \in \mathrm{RM}_4(2, 2)
   $$
   (32-bit outer mask `0x00bf57b7`, weight $12$ on $AG(2, 4)$, vanishing precisely on the $4$-point affine box $\{(1, 0), (1, 1), (\omega^2, 0), (\omega^2, 1)\}$). The union $Q_{256} = H_0 \cup H_1$ is an $8$-dimensional $\mathbb{F}_2$-affine $\mathrm{rc}_{16}$-closed code with zero fixed points and linear outer-16 weight enumerator
   $$
   A_0 = 1,\quad A_8 = 6,\quad A_{11} = 96,\quad A_{12} = 112,\quad A_{15} = 32,\quad A_{16} = 9.
   $$
   Keeping the **$6$ orbits** of $H_1$ at $\mathrm{gc}_{16} \in \{7, 8\}$ (all $6$ have $\mathrm{gc}_{16} = 7$) that lie at outer-16 distance $\ge 11$ from all $36$ orbits of $H_0$ yields **$42$ RC orbits** (`18` at $\mathrm{gc}_{16} = 7$, `24` at $\mathrm{gc}_{16} = 8$).
3. **Parity-skew center-lift theorem (`sw11 == 0`)**:
   Every single one of the $96$ weight-$11$ differences in $Q_{256}$ has **odd** outer-16 GC weight (`wt11_odd_gc_count = 96`, `wt11_even_gc_count = 0`). Consequently, among all $\binom{42}{2} = 861$ pairs of selected orbits, every same-weight pair ($\mathrm{gc}_{16} = 7$ with $7$, or $8$ with $8$) already has outer-16 distance $\ge 12$, while every cross-weight pair ($\mathrm{gc}_{16} = 7$ with $8$) has outer-16 distance $\ge 11$. Inserting center base `C` (mate `G`) for $\mathrm{gc}_{16} = 7$ and `A` (mate `T`) for $\mathrm{gc}_{16} = 8$ automatically adds $+1$ to every cross-weight pair and every self-RC pair, lifting all distances to $\ge 12$ and yielding **$42$ canonical RC pairs ($84$ distinct 17-letter DNA words of constant GC weight $8$)** with center-base balance `{'A': 24, 'C': 18, 'G': 18, 'T': 24}`.
4. **Exact algebraic optimality**:
   Independent exact checks confirm $\alpha(Q_{256}) = 42$ (exact branch-and-bound maximum independent set across all $60$ outer-16 weight-$\{7, 8\}$ orbits of $Q_{256}$) and **100% maximality + 1- and 2-exchange optimality across all $8{,}192$ $\mathrm{rc}_{16}$-closed cosets of $H_0$** ($1{,}048{,}576$ outer-16 words: `0` zero-conflict orbits, `0` 1-for-2 exchanges, `0` 2-for-3 exchanges).

### 3. Exact 4-distance pairwise and self-RC histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{84}{2} = 3{,}486$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $42$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{42}{2} = 861$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{42}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–11 | 0 | 0 | 0 | 0 |
| 12 | 0 | 561 | 499 | 2,120 |
| 13 | 42 | 185 | 213 | 838 |
| 14 | 0 | 0 | 0 | 0 |
| 15 | 0 | 0 | 0 | 0 |
| 16 | 0 | 104 | 129 | 466 |
| 17 | 0 | 11 | 20 | 62 |
| **Total** | **42** | **861** | **861** | **3,486** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`):
- $42$ sorted canonical representatives: `100f1e0d9e8892292ae704c55fbb017d3eb69a142fa6c53fba07860caec132f9`
- $84$ sorted words of $C \cup \mathrm{rc}(C)$: `7b4f8cb16371438a89c9871ac2125183b28410548a901d1834e3cf55d3a26c09`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$

1. **Exact 6-term pure-integer PSD + occupancy dual refutation on $S(16, 7)$ at $d = 12$**:
   On the constant-GC association scheme $S(16, 7)$ ($W_{\mathrm{sub}} = 7$, $W_{2,\mathrm{sub}} = 9$), every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r \in \{0, \dots, 7\}$ counts GC-to-AT switches, $j \in \{0, \dots, u\}$ counts mismatches on the $u = 7 - r$ shared GC positions, and $t \in \{0, \dots, v\}$ counts mismatches on the $v = 9 - r$ shared AT positions, with $d_H(x, y) = 2r + j + t$. For any code $C_{\mathrm{sub}} \subseteq S(16, 7)$ of size $m$ and minimum distance $\ge 12$:
   - **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$,
     $$
     K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}\;
     K_a^{(u)}(j)\, K_b^{(v)}(t)\,
     \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
     $$
     satisfies $\sum_{x, y \in C_{\mathrm{sub}}} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$ (an explicit signed-pair Gram inner product).
   - **Occupancy-cell discrete convexity**: For each cell signature $(a, b, c, d)$,
     $$
     K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}
     \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
     $$
     satisfies $\sum_{x, y \in C_{\mathrm{sub}}} K^{\mathrm{cell}}_{a,b,c,d}(x, y) = \sum_\gamma n_\gamma^2 \ge H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where $N_{\mathrm{cell}} = \binom{16}{a}\binom{16-a}{b}\binom{16-a-b}{c}\binom{16-a-b-c}{d} 2^{a+b}$ and $m \binom{7}{a}\binom{9}{b}\binom{7-a}{c}\binom{9-b}{d} = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$).

   Combining just **3 positive integer PSD terms** and **3 positive integer occupancy-cell terms**:
   - `PSD_TERMS_SUB`: `(0, 0, 2)` weight `1`, `(0, 1, 1)` weight `32`, `(0, 2, 0)` weight `476`
   - `CELL_TERMS_SUB`: `(0, 0, 2, 0)` weight `56`, `(0, 2, 0, 0)` weight `805`, `(1, 1, 0, 0)` weight `1355`

   `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision integer arithmetic across all **$97$ admissible triples** $(r, j, t)$ with $2r + j + t \ge 12$, and additionally verifies PSD nonnegativity and occupancy convexity empirically across all $34$ GC-coordinate slices of our $84$-word closure $C \cup \mathrm{rc}(C)$ (total $672 = 84 \times 8$ GC hits; largest slice at position $1$, letter `C`, size $22$: PSD value $480{,}624 \ge 0$, occupancy sum $5{,}018{,}978 \ge 4{,}272{,}834$). For $m = 54$:
   - Diagonal value $S_0 = F(0, 0, 0) = 151{,}809$
   - Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 12} F(r, j, t) = 5{,}376$ (attained at $(6, 0, 3)$, $(6, 1, 3)$, and $(7, 0, 2)$)
   - Guaranteed integer occupancy floor $H = 23{,}616{,}426$
   - Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 23{,}583{,}798$
   - Exact positive contradiction gap:
     $$
     H - \mathrm{cap} = 32{,}628 > 0.
     $$
   Hence no code of size $m = 54$ (and therefore no code of size $\ge 54$) exists in $S(16, 7)$ at $d = 12$, certifying $A_4^{\mathrm{GC}}(16, 12, 7) \le 53$.
2. **1-step GC-Johnson lift**: Double-counting GC letters across any ordinary constant-GC code $C' \subseteq S(17, 8)$ of minimum distance $\ge 12$ yields
   $$
   8\,|C'| = \sum_{j=0}^{16} \sum_{b \in \{\mathrm{C}, \mathrm{G}\}} |\{x \in C' : x_j = b\}| \le 2 \cdot 17 \cdot A_4^{\mathrm{GC}}(16, 12, 7) \le 34 \times 53 = 1{,}802,
   $$
   whence $A_4^{\mathrm{GC}}(17, 12, 8) \le \lfloor 1{,}802 / 8 \rfloor = 225$.
3. **Disjoint-union RC halving**: Any reverse-complement code $C$ of size $K$ at $(17, 12, 8)$ satisfies $d_H(x, \mathrm{rc}(x)) \ge 12 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C \cup \mathrm{rc}(C)$ is a valid ordinary code of size $2K$ in $S(17, 8)$ at $d = 12$. Hence $2K \le 225 \implies K \le \lfloor 225 / 2 \rfloor = 112$.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $42$ sorted canonical 17-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all algebraic invariants, distance histograms, and the exact 6-term upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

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
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC_RC", 17, 12, 8)
assert len(reps) == rec["lower_bound"] == 42
assert all(len(w) == 17 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 8 and w < rc(w) for w in reps)
assert all(reps[i] < reps[i + 1] for i in range(len(reps) - 1))
assert hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
full = sorted(reps + [rc(w) for w in reps])
assert len(set(full)) == 84
assert hashlib.sha256(("\n".join(full) + "\n").encode("ascii")).hexdigest() == lb["full_84_sorted_sha256"]
assert min(sum(a != b for a, b in zip(w, rc(w))) for w in reps) == 13
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(84) for j in range(i + 1, 84)) == 12
assert claim == {"interval": ["42", "112"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`1.3421 s` / `0.7111 s`** (in-container Python 3.12 `getrusage`: **`0.2148 s`** wall, `0.0996 s` user, `0.0372 s` sys), stdout **`3,473 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,664 KiB` (`17.25 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`ctypes`/`eval`/`exec` references, `0` warnings (`-W error`), imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_17_12_8_rc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `42` strictly sorted distinct 17-char `{A, C, G, T}` representatives with exact GC weight `8` and `w < rc(w)`, reconstructed all `84` words of $C \cup \mathrm{rc}(C)$, brute-forced all `42` self-RC distances and all `3,486` unordered pairs character-by-character (`min_full = 12`, `min_self = 13`, matching `self_rc`, `rep_rep`, `rep_rc_other`, and `full` histograms and `shasum -a 256` digests bit-for-bit).
- **Independent polynomial-Krawtchouk + Gram-matrix PSD exact-integer UB audit (`audit_ub_17_12_8.py`)**: parsed ONLY `PSD_TERMS_SUB` and `CELL_TERMS_SUB` from `run.py` AST plus Docker Run 1 stdout line 1, verified the explicit signed-pair Gram-matrix PSD identity across all `40` `(a, b, ell)` modes and all `40` states (`1,600` exact checks) on $S(7, 3)$, evaluated $K_a^{(u)}(j)$ via explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast via factorial-binomial Hahn form on $S(16, 7)$, matching `checked_triples = 97`, `binding_max_off_states = [[6, 0, 3], [6, 1, 3], [7, 0, 2]]`, `diag = 151,809`, `max_off = 5,376`, `cap = 23,583,798`, `floor = 23,616,426`, `gap = 32,628 > 0`, $A_4^{\mathrm{GC}}(16, 12, 7) \le 53$, 1-step GC-Johnson $\lfloor 34 \times 53 / 8 \rfloor = 225$, and RC halving $\lfloor 225 / 2 \rfloor = 112$ bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#936 (mrcoven94-153, A_4^{GC,RC}(15, 10, 7))`, `#916 (mrcoven94-152, A_4^{GC,RC}(15, 9, 7))`, `#900 (mrcoven94-151, A_4^{GC,RC}(20, 13, 10))`, `#894 (mrcoven94-150, A_4^{GC,RC}(20, 14, 10))`, `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145)`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142)`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139)`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830`, `#829 (mrcoven94-126)`, `#779 (A_4^GC(17, 5, 8))`, `#773 (A_4^GC(17, 6, 8))`, `#768 (A_4^GC(17, 7, 8))`, `#764 (A_4^GC(17, 9, 8))`, `#749 (A_4^GC(17, 10, 8))`, `#744 (A_4^GC(17, 11, 8))`, `#739 (A_4^{GC,RC}(17, 8, 8))`, `#728 (A_4^{GC,RC}(17, 10, 8))`, `#719 (A_4^{GC,RC}(17, 9, 8))`, `#680 (A_4^{GC,RC}(17, 4, 8))`, `#668 (A_4^{GC,RC}(17, 3, 8))`, `#664 (A_4^{GC,RC}(17, 6, 8))`, `#662 (A_4^{GC,RC}(17, 7, 8))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10, A_4^{GC,RC}(17, 5, 8))`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#480 (faisven22-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, second table: $A_4^{\mathrm{GC,RC}}(17, 12, 8) \ge 30$; first table: $A_4^{\mathrm{GC}}(17, 12, 8) \ge 123$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Table 8: $A_4^{\mathrm{GC,RC}}(17, 12, 8) \ge 30$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XII (`30` at RC $(17, 12, 8)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, zero length-17 entries).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
