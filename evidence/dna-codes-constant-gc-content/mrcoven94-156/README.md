# 47 reverse-complement constant-GC DNA pairs at $(19, 13, 9)$

$$
\boxed{47 \le A_4^{\mathrm{GC,RC}}(19, 13, 9) \le 225}
$$

This submission improves a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(19, 13, 9)$ of length $n = 19$, minimum Hamming distance $d = 13$, and constant GC content $w = 9$ ($\lfloor n / 2 \rfloor$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 13$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 13$ for every $x \in C$).

The explicit witness is a **pure-algebraic two-coset code** containing **$47$ sorted canonical 19-letter DNA representatives** ($94$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $9$, zero self-RC fixed points, minimum self-RC distance $13$ across all $47$ pairs (`13: 19`, `15: 20`, `19: 8`), and minimum pairwise Hamming distance $13$ across all $\binom{94}{2} = 4{,}371$ unordered pairs in $C \cup \mathrm{rc}(C)$. It achieves a **$+20.51\%$ breakthrough** (`+8` reverse-complement pairs) over every published benchmark, with **zero open PRs on reverse-complement $A_4^{\mathrm{GC,RC}}(19, 13, 9)$** and **zero entries in `owhs/DNA_GC_codes_2026`**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(19, 13, 9)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`39 v`) | 39 | +8 | +20.5128% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 39 | +8 | +20.5128% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 39 | +8 | +20.5128% |

The upper bound **$A_4^{\mathrm{GC,RC}}(19, 13, 9) \le 225$** is certified by a **direct 19-term pure-integer PSD + occupancy dual refutation** (`17` degree-$\le 3$ PSD modes plus `2` degree-3 exact-letter occupancy cells `(1, 2, 0, 0)` and `(3, 0, 0, 0)`) of $m = 452$ on the constant-GC association scheme $S(19, 9)$ at $d = 13$ across all $202$ admissible $(r, j, t)$ triples with $2r + j + t \ge 13$. This certifies $A_4^{\mathrm{GC}}(19, 13, 9) \le 451$ and, by disjoint-union RC halving, $A_4^{\mathrm{GC,RC}}(19, 13, 9) \le \lfloor 451 / 2 \rfloor = 225$—cutting **$-2$ RC pairs** (`-3` ordinary words) strictly below the raw $S(19, 9)$ Delsarte LP ceiling ($\lfloor 454 / 2 \rfloor = 227$). The exact value of $A_4^{\mathrm{GC,RC}}(19, 13, 9)$ remains open.

---

## Scope, uniqueness, and cell selection

All $164$ open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#949 (mrcoven94-155, A_4^{GC}(15, 11, 7))` (repo head `#951`) were audited live on December 15, 2026. While sibling PR `#784 (mrcoven94-92)` covers ordinary constant-GC $A_4^{\mathrm{GC}}(19, 13, 9)$ (`[112, 451]`), `#759` covers ordinary $A_4^{\mathrm{GC}}(19, 14, 9)$, and `#552 (marko-vasic-1)` closes reverse-complement $A_4^{\mathrm{GC,RC}}(19, 15, 9) = 9$, **zero open PRs** claim reverse-complement $A_4^{\mathrm{GC,RC}}(19, 13, 9)$. In [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json), there are zero entries at $(19, 13, 9)$. Across [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`39 v`), [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) (`39`), and [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) (`39`), the best published reverse-complement lower bound at $(19, 13, 9)$ stands unchanged at $39$.

---

## Lower-bound construction: Two-coset parity-locked $e_{\mathrm{rc}}$-twisted $T$-equivariant $K = 7$ additive code

### 1. Fixed-point-free $e_{\mathrm{rc}}$-twisted $T$-equivariance and exact center parity lock
Identify $\mathbb{F}_2^7$ with integers `0..127`, and let $T : \mathbb{F}_2^7 \to \mathbb{F}_2^7$ be the symmetric linear involution swapping bit pairs $(0, 1)$, $(2, 3)$, and $(4, 5)$ while fixing bit $6$, with twist vector $e_{\mathrm{rc}} = 2^6 = 64 \in \mathrm{Fix}(T) \setminus \mathrm{Im}(T + I)$. Then $\sigma(u) = T(u) \oplus e_{\mathrm{rc}}$ is a **fixed-point-free involution** on all $128$ vectors of $\mathbb{F}_2^7$.

Encode each DNA base by $(g, t) \in \mathbb{F}_2^2$ via `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`, so Watson–Crick complement flips $t \mapsto t \oplus 1$ while preserving the GC bit $g$. Define the $128$-word $\mathbb{F}_2$-additive quaternary core $C_0 \subseteq \mathbb{F}_4^{19}$ via $19$ pairs of $7$-bit columns `(G_VEC, T_VEC)`:
```text
G_VEC = (94, 100, 56, 81, 27, 10, 87, 59, 40, 15, 20, 55, 107, 5, 39, 98, 52, 88, 109)
T_VEC = (75, 42, 14, 43, 53, 126, 92, 110, 4, 124, 8, 93, 108, 125, 58, 23, 13, 21, 71)
```
satisfying three exact structural invariants verified inside `run.py`:
1. **Mirror-pair $T$-equivariance**: $G_{18 - m} = T(G_m)$ and $T_{18 - m} = T(T_m)$ for every outer mirror pair $m \in \{0, \dots, 8\}$, with center columns $G_9 = 15 \in \mathrm{Fix}(T)$ ($\langle G_9, e_{\mathrm{rc}}\rangle_2 = 0$) and $T_9 = 124 \in \mathrm{Fix}(T)$ ($\langle T_9, e_{\mathrm{rc}}\rangle_2 = 1$).
2. **Exact center parity lock**:
   $$
   G_9 = \bigoplus_{m=0}^{8} \bigl(G_m \oplus T(G_m)\bigr) = 15.
   $$
   Because $\langle G_m \oplus T(G_m), u\rangle_2 = \langle G_m, u\rangle_2 \oplus \langle G_{18-m}, u\rangle_2$, this single linear identity locks $\bigoplus_{i=0}^{18} G_i = 0$ in $\mathbb{F}_2^7$, guaranteeing that **all $128$ codewords** of any self-RC coset carry strictly **odd** GC weight (doubling concentration on $w = 9$).
3. **Minimum distance $d_{\min}(C_0) = 13$**: Across all $128$ vectors $u \in \mathbb{F}_2^7$, $C_0$ has exact quaternary Hamming weight enumerator
   $$
   A_0 = 1,\quad A_{13} = 42,\quad A_{14} = 44,\quad A_{15} = 19,\quad A_{16} = 9,\quad A_{17} = 2,\quad A_{18} = 10,\quad A_{19} = 1.
   $$

### 2. Two self-RC palindromically related cosets: $42 + 5 = 47$ RC pairs ($94$ words)
For any shift pair $(S_g, S_p) \in \{0, \dots, 2^{19} - 1\}^2$ satisfying the outer self-RC equations
$$
(S_g)_m \oplus (S_g)_{18 - m} = \langle G_m, e_{\mathrm{rc}}\rangle_2, \qquad
(S_p)_m \oplus (S_p)_{18 - m} = 1 \oplus \langle T_m, e_{\mathrm{rc}}\rangle_2 \qquad (m = 0, \dots, 8)
$$
and odd center parity $(S_g)_9 = 1 \oplus \bigoplus_{m=0}^{8}\langle G_m, e_{\mathrm{rc}}\rangle_2$, every word $x(u) = (g_0(u) \oplus S_g,\; p_0(u) \oplus S_p)$ satisfies $\mathrm{rc}(x(u)) = x(T(u) \oplus e_{\mathrm{rc}})$ identically with zero fixed points and strictly odd GC weight:
- **Coset 0** (`SG0 = 199373`, `SP0 = 246784`): all $128$ words have odd GC weight with histogram `3:2, 5:2, 7:12, 9:84, 11:10, 13:10, 15:8`, yielding **$42$ canonical RC pairs** (`84` words, $65.625\%$ of $128$, zero exclusions).
- **Coset 1** (`SG1 = 307746`, `SP1 = 163564`): differs from Coset 0 by a purely palindromic shift pair $(\Delta S_g, \Delta S_p) = (506095, 113388)$; all $128$ words have odd GC weight with histogram `5:8, 7:10, 9:74, 11:20, 13:12, 15:2, 17:2`, adjoining **$+5$ additional compatible RC pairs** (`10` words) at Hamming distance $\ge 13$ from all $84$ words of Coset 0.

Taking the union produces **$47$ canonical RC pairs ($94$ distinct 19-letter DNA words of constant GC weight $9$)** with center-base balance `{'A': 32, 'C': 15, 'G': 15, 'T': 32}` (exact `A == T` and `C == G` RC symmetry at center position $9$).

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{94}{2} = 4{,}371$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $47$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{47}{2} = 1{,}081$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{47}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–12 | 0 | 0 | 0 | 0 |
| 13 | 19 | 362 | 359 | 1,461 |
| 14 | 0 | 403 | 369 | 1,544 |
| 15 | 20 | 154 | 130 | 588 |
| 16 | 0 | 74 | 87 | 322 |
| 17 | 0 | 20 | 44 | 128 |
| 18 | 0 | 60 | 88 | 296 |
| 19 | 8 | 8 | 4 | 32 |
| **Total** | **47** | **1,081** | **1,081** | **4,371** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`):
- $47$ sorted canonical representatives: `ec0b1b3268c8308e0ed42aec0a6b73bdaad7453b74cd1c3b702ccb80c52e6161`
- $94$ sorted words of $C \cup \mathrm{rc}(C)$: `0e4319329c9b04a99b6a45e717c0811228065f86447e3fa0b55fd77ca6337250`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(19, 13, 9) \le 225$

1. **Exact 19-term pure-integer PSD + occupancy dual refutation of $m = 452$ on $S(19, 9)$ at $d = 13$**:
   On the constant-GC association scheme $S(19, 9)$ ($W = 9$, $W_2 = 10$), every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r \in \{0, \dots, 9\}$ counts GC-to-AT switches, $j \in \{0, \dots, u\}$ counts mismatches on the $u = 9 - r$ shared GC positions, and $t \in \{0, \dots, v\}$ counts mismatches on the $v = 10 - r$ shared AT positions, with $d_H(x, y) = 2r + j + t$. For any code $C' \subseteq S(19, 9)$ of size $m$ and minimum distance $\ge 13$:
   - **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$,
     $$
     K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}\;
     K_a^{(u)}(j)\, K_b^{(v)}(t)\,
     \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
     $$
     satisfies $\sum_{x, y \in C'} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$ (an explicit signed-pair Gram inner product).
   - **Occupancy-cell discrete convexity**: For each exact-letter cell signature $(a, b, 0, 0)$,
     $$
     K^{\mathrm{cell}}_{a,b,0,0}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}
     \binom{u - j}{a}\binom{v - t}{b}
     $$
     satisfies $\sum_{x, y \in C'} K^{\mathrm{cell}}_{a,b,0,0}(x, y) = \sum_\gamma n_\gamma^2 \ge H_{a,b,0,0}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where $N_{\mathrm{cell}} = \binom{19}{a}\binom{19-a}{b} 2^{a+b}$ and $m \binom{9}{a}\binom{10}{b} = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$).

   Combining **17 positive integer degree-$\le 3$ PSD terms** and **2 positive integer degree-3 occupancy-cell terms** (`(1, 2, 0, 0)` with weight `546193088` and `(3, 0, 0, 0)` with weight `989778960`), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision integer arithmetic across all **$202$ admissible triples** $(r, j, t)$ with $2r + j + t \ge 13$, and empirically checks PSD nonnegativity, occupancy convexity, and the dual cap directly on our $94$-word closure $C \cup \mathrm{rc}(C)$ (`76` distinct $(r, j, t)$ states: PSD value `43,636,023,853,856 >= 0`, occupancy sum `57,745,747,831,872 >= 45,076,530,680,064`). For $m = 452$:
   - Diagonal value $S_0 = F(0, 0, 0) = 907{,}199{,}818{,}560$
   - Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 13} F(r, j, t) = 2{,}762{,}649{,}792$ (attained uniquely at $(8, 0, 1)$)
   - Guaranteed integer occupancy floor $H = 973{,}228{,}696{,}906{,}752$
   - Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 973{,}226{,}003{,}387{,}904$
   - Exact positive contradiction gap:
     $$
     H - \mathrm{cap} = 2{,}693{,}518{,}848 > 0.
     $$
   Hence no code of size $m = 452$ (and therefore no code of size $\ge 452$) exists in $S(19, 9)$ at $d = 13$, certifying $A_4^{\mathrm{GC}}(19, 13, 9) \le 451$.

2. **Disjoint-union RC halving**: Any reverse-complement code $C$ of size $K$ at $(19, 13, 9)$ satisfies $d_H(x, \mathrm{rc}(x)) \ge 13 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C \cup \mathrm{rc}(C)$ is a valid ordinary constant-GC code of size $2K$ in $S(19, 9)$ at $d = 13$. Hence $2K \le 451 \implies K \le \lfloor 451 / 2 \rfloor = 225$.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $47$ sorted canonical 19-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all algebraic invariants, distance histograms, and the exact 19-term upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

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
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC_RC", 19, 13, 9)
assert len(reps) == rec["lower_bound"] == 47
assert all(len(w) == 19 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 9 and w < rc(w) for w in reps)
assert all(reps[i] < reps[i + 1] for i in range(len(reps) - 1))
assert hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
full = sorted(reps + [rc(w) for w in reps])
assert len(set(full)) == 94
assert hashlib.sha256(("\n".join(full) + "\n").encode("ascii")).hexdigest() == lb["full_94_sorted_sha256"]
assert min(sum(a != b for a, b in zip(w, rc(w))) for w in reps) == 13
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(94) for j in range(i + 1, 94)) == 13
assert claim == {"interval": ["47", "225"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`0.6935 s` / `0.3990 s`** (in-container Python 3.12 `getrusage`: **`0.0844 s`** wall, `0.0560 s` user, `0.0156 s` sys), stdout **`3,668 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,280 KiB` (`16.875 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`complex`/`ctypes`/`eval`/`exec` references, `0` warnings (`-W error`), imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 witness audit (`audit_19_13_9_rc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `47` strictly sorted distinct 19-char `{A, C, G, T}` representatives with exact GC weight `9` and `w < rc(w)`, reconstructed all `94` words of $C \cup \mathrm{rc}(C)$, brute-forced all `47` self-RC distances and all `4,371` unordered pairs character-by-character (`min_full = 13`, `min_self = 13`, center counts `A:32, C:15, G:15, T:32`, matching `self_rc`, `rep_rep`, `rep_rc_other`, and `full` histograms and external `shasum -a 256` digests bit-for-bit).
- **Independent polynomial-Krawtchouk + Gram-matrix PSD + direct cell-hash UB audit (`audit_ub_19_13_9.py`)**: parsed ONLY `PSD_TERMS` and `CELL_TERMS` from `run.py` AST plus Docker Run 1 stdout line 1, verified the explicit signed-pair Gram-matrix PSD identity across all `39` nontrivial `(a, b, ell)` modes and all `40` states (`1,560` exact checks) on $S(7, 3)$, directly hashed every `(1, 2, 0, 0)` and `(3, 0, 0, 0)` exact-letter cell across all `94` closure words (`direct_cell_sum = 57,745,747,831,872`), and evaluated $K_a^{(u)}(j)$ via explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast via factorial Hahn form on $S(19, 9)$, matching `checked_triples = 202`, `binding_max_off_states = [[8, 0, 1]]`, `diag = 907,199,818,560`, `max_off = 2,762,649,792`, `cap = 973,226,003,387,904`, `floor = 973,228,696,906,752`, `gap = 2,693,518,848 > 0`, $A_4^{\mathrm{GC}}(19, 13, 9) \le 451$, and RC halving $\lfloor 451 / 2 \rfloor = 225$ bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#949 (mrcoven94-155, A_4^{GC}(15, 11, 7))`, `#943 (mrcoven94-154, A_4^{GC,RC}(17, 12, 8))`, `#936 (mrcoven94-153, A_4^{GC,RC}(15, 10, 7))`, `#916 (mrcoven94-152, A_4^{GC,RC}(15, 9, 7))`, `#900 (mrcoven94-151, A_4^{GC,RC}(20, 13, 10))`, `#894 (mrcoven94-150, A_4^{GC,RC}(20, 14, 10))`, `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145)`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142)`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139)`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830 (mrcoven94-127)`, `#829 (mrcoven94-126)`, `#784 (mrcoven94-92, A_4^{GC}(19, 13, 9))`, `#759 (A_4^{GC}(19, 14, 9))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1, A_4^{GC,RC}(19, 15, 9))`, `#480 (faisven22-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, second table: $A_4^{\mathrm{GC,RC}}(19, 13, 9) \ge 39$; first table: $A_4^{\mathrm{GC}}(19, 13, 9) \ge 83$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Table 8: $A_4^{\mathrm{GC,RC}}(19, 13, 9) \ge 39$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XII (`39` at RC $(19, 13, 9)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, zero entries at $(19, 13, 9)$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
